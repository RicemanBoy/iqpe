from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
import numpy as np
import time
from contextlib import contextmanager
import bisect
import warnings
import weakref

from qiskit_aer import AerSimulator
from qiskit_aer.quantum_info.states.aer_state import AerState
from qiskit.circuit import Instruction

from qiskit_aer.noise import (NoiseModel, pauli_error)

from qiskit.circuit.library import UnitaryGate

##########################################################################################################################
# Memory optimized simulation: exactly ONE statevector at all times
#
# steane_ftec_leon.py simulates Steane7q piece by piece: build circuit -> AerSimulator.run(shots=1) -> save_statevector ->
# reset_qec(): new circuit starting with set_statevector(psi) -> ...  During every run that are 3 statevectors at once
# (old psi in the circuit, Aer's working copy, the saved result).
#
# Here every gate is applied immediately to one statevector that lives inside Aer (AerState) for the whole trajectory.
# Mid-circuit measurements collapse that state directly and their outcomes are kept as python ints, so the classical
# decoding (flags, syndromes, magic readout) reads them right away. The Pauli noise of the NoiseModel is sampled per gate
# exactly like Aer does in a 1-shot run (error after the gate, also inside taken if_test branches, none on
# reset/measure/swap/cz/unitary). Next to the state, a plain QuantumCircuit WITHOUT any statevector is recorded
# (OneStateCircuit.circuit), split into the same segments as before, so gates()/gate_depth_count()/countallgates give the
# same numbers as steane_ftec_leon.py.
##########################################################################################################################

def _parse_pauli_noise(noise_model):        #NoiseModel -> {gate name: (cumulative probabilities, [((pauli, local qubit), ...) per outcome])}
    table = {}
    if noise_model is None:
        return table
    for err in noise_model.to_dict()["errors"]:
        if err.get("type") != "qerror" or err.get("gate_qubits") or err.get("noise_qubits"):
            raise NotImplementedError("OneStateCircuit only supports all-qubit Pauli errors, got: {}".format(err.get("type")))
        if set(err["operations"]) & {"measure", "reset"}:
            raise NotImplementedError("OneStateCircuit does not support errors on measure/reset")
        outcomes = []
        for ins_list in err["instructions"]:
            paulis = []
            for ins in ins_list:
                if ins["name"] == "pauli":                      #label is little endian: label[-1] acts on qubits[0]
                    label = ins["params"][0]
                    for j, q in enumerate(ins["qubits"]):
                        if label[-1 - j] != "I":
                            paulis.append((label[-1 - j], q))
                elif ins["name"] in ("x", "y", "z"):
                    paulis.append((ins["name"].upper(), ins["qubits"][0]))
                elif ins["name"] != "id":
                    raise NotImplementedError("OneStateCircuit only supports Pauli errors, got: {}".format(ins["name"]))
            outcomes.append(tuple(paulis))
        if not any(outcomes):                   #e.g. noise = 0: only identities, nothing to sample
            continue
        cum = [float(c) for c in np.cumsum(err["probabilities"])]
        for op in err["operations"]:
            table[op] = (cum, outcomes)
    return table


class OneStateCircuit:
    """Stands in for the part of QuantumCircuit that Steane7q uses, but holds exactly one statevector (in Aer) and applies
    every gate immediately. count_ops()/depth()/cregs are answered by the recorded circuit (no statevector inside)."""

    _open = weakref.WeakSet()               #all instances whose statevector is still allocated

    def __init__(self, qreg: QuantumRegister, *cregs, noise_model = None):
        self.num_qubits = len(qreg)
        self.circuit = QuantumCircuit(qreg, *cregs)     #record only, for gate counting / drawing / register layout
        self._clbits = {}                       #Clbit -> measured value (0 if never measured, like a fresh classical register)
        self._cond = []                         #stack of if_test conditions we are currently inside
        self._active = True                     #False inside an if_test branch that is not taken
        self.set_noise_model(noise_model)

        if any(not other.closed for other in OneStateCircuit._open):
            warnings.warn("Another OneStateCircuit still holds a statevector, call .close() on the old Steane7q first "
                          "(otherwise two statevectors are in memory at the same time).", RuntimeWarning, stacklevel=3)
        self._state = AerState(method="statevector")
        self._state.allocate_qubits(self.num_qubits)
        self._state.initialize()                                #|0...0>, the only statevector of this trajectory
        self._state.set_seed(int(np.random.randint(2**31)))     #measurement randomness follows np.random (seed np.random for reproducible runs)
        OneStateCircuit._open.add(self)

    ######################## state handling ########################
    @property
    def closed(self):
        return self._state is None

    def close(self):                        #free the statevector; the recorded circuit (count_ops/depth) stays usable
        state, self._state = self._state, None
        if state is not None:
            #AerState.close() alone fails for allocated states in qiskit-aer 0.17 and keeps the buffer in _moved_data:
            #move it to numpy (no copy), close, and drop the reference so the memory is really freed
            state.move_to_ndarray()
            state.close()
            state._moved_data = None

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

    def _require_state(self):
        if self._state is None:
            raise RuntimeError("The statevector of this circuit was already freed with close().")
        return self._state

    def set_noise_model(self, noise_model):
        self._noise = _parse_pauli_noise(noise_model)

    def restart_segment(self, *cregs):      #what reset_qec() did with "new QuantumCircuit + set_statevector(psi)", without touching the state
        qr = QuantumRegister(self.num_qubits, "q")
        self.circuit = QuantumCircuit(qr, *cregs)
        placeholder = Instruction("set_statevector", self.num_qubits, 0, [])    #no data inside, keeps count_ops identical
        placeholder._directive = True       #like Aer's SetStatevector, so depth() skips it as before
        self.circuit.append(placeholder, qr)
        self._clbits.clear()               #the new circuit had fresh classical registers

    def clbit_value(self, clbit):
        return self._clbits.get(clbit, 0)

    def bitstring(self):                    #the (only) key of Aer's 1-shot counts, spaces removed: last added register first, MSB first
        return "".join("".join(str(self.clbit_value(bit)) for bit in reversed(reg)) for reg in reversed(self.circuit.cregs))

    def segment_noise_matches(self, noise_model):   #True if noise_model acts like the current one on every gate of this segment
        other = _parse_pauli_noise(noise_model)
        names = set()
        def collect(circ):
            for ins in circ.data:
                names.add(ins.operation.name)
                for block in getattr(ins.operation, "blocks", ()):
                    collect(block)
        collect(self.circuit)
        return all(self._noise.get(name) == other.get(name) for name in names)

    ######################## noise ########################
    def _apply_noise(self, name, qubits):
        entry = self._noise.get(name)
        if entry is None:
            return
        cum, outcomes = entry
        k = min(bisect.bisect_right(cum, np.random.random()), len(outcomes) - 1)
        for pauli, j in outcomes[k]:
            q = qubits[j]
            if pauli == "X":
                self._state.apply_x(q)
            elif pauli == "Z":
                self._state.apply_z(q)
            else:
                self._state.apply_y(q)

    def _run(self, name, qubits, apply = None):     #apply the gate (+ its noise) if we are not inside a skipped if_test branch
        if self._active:
            self._require_state()
            if apply is not None:
                apply()
            self._apply_noise(name, qubits)

    def _idx(self, q):                      #int or Qubit --> qubit index
        if isinstance(q, (int, np.integer)):
            return int(q)
        return self.circuit.find_bit(q).index

    ######################## gates (same signatures as QuantumCircuit) ########################
    def id(self, q):
        self.circuit.id(q); q = self._idx(q)
        self._run("id", (q,))

    def x(self, q):
        self.circuit.x(q); q = self._idx(q)
        self._run("x", (q,), lambda: self._state.apply_x(q))

    def y(self, q):
        self.circuit.y(q); q = self._idx(q)
        self._run("y", (q,), lambda: self._state.apply_y(q))

    def z(self, q):
        self.circuit.z(q); q = self._idx(q)
        self._run("z", (q,), lambda: self._state.apply_z(q))

    def h(self, q):
        self.circuit.h(q); q = self._idx(q)
        self._run("h", (q,), lambda: self._state.apply_h(q))

    def _phase(self, name, lam, q):         #U(0, 0, lam) = diag(1, e^{i lam}) exactly (s, sdg, t, tdg)
        getattr(self.circuit, name)(q); q = self._idx(q)
        self._run(name, (q,), lambda: self._state.apply_u(q, 0.0, 0.0, lam))

    def s(self, q):
        self._phase("s", np.pi/2, q)

    def sdg(self, q):
        self._phase("sdg", -np.pi/2, q)

    def t(self, q):
        self._phase("t", np.pi/4, q)

    def tdg(self, q):
        self._phase("tdg", -np.pi/4, q)

    def rx(self, theta, q):
        self.circuit.rx(theta, q); q = self._idx(q)
        self._run("rx", (q,), lambda: self._state.apply_u(q, float(theta), -np.pi/2, np.pi/2))    #U(theta, -pi/2, pi/2) = RX(theta)

    def ry(self, theta, q):
        self.circuit.ry(theta, q); q = self._idx(q)
        self._run("ry", (q,), lambda: self._state.apply_u(q, float(theta), 0.0, 0.0))             #U(theta, 0, 0) = RY(theta)

    def cx(self, c, t):
        self.circuit.cx(c, t); c, t = self._idx(c), self._idx(t)
        self._run("cx", (c, t), lambda: self._state.apply_cx(c, t))

    def cz(self, c, t):
        self.circuit.cz(c, t); c, t = self._idx(c), self._idx(t)
        self._run("cz", (c, t), lambda: self._state.apply_cz(c, t))

    def ccx(self, c1, c2, t):
        self.circuit.ccx(c1, c2, t); c1, c2, t = self._idx(c1), self._idx(c2), self._idx(t)
        self._run("ccx", (c1, c2, t), lambda: self._state.apply_mcx([c1, c2], t))

    def swap(self, a, b):
        self.circuit.swap(a, b); a, b = self._idx(a), self._idx(b)
        self._run("swap", (a, b), lambda: self._state.apply_mcswap([], a, b))

    def reset(self, q):
        self.circuit.reset(q); q = self._idx(q)
        self._run("reset", (q,), lambda: self._state.apply_reset([q]))

    def measure(self, q, clbit):
        self.circuit.measure(q, clbit); q = self._idx(q)
        def apply():
            self._clbits[clbit] = int(self._state.apply_measure([q]))
        self._run("measure", (q,), apply)

    def append(self, operation, qargs):     #only for the ideal UnitaryGates (h_ideal, cx_ideal, ...)
        if not isinstance(operation, UnitaryGate):
            raise NotImplementedError("OneStateCircuit.append only supports UnitaryGate, got {}".format(operation.name))
        self.circuit.append(operation, qargs)
        qubits = [self._idx(q) for q in qargs]
        self._run(operation.name, tuple(qubits), lambda: self._state.apply_unitary(qubits, operation.to_matrix()))

    ######################## classical ########################
    def add_register(self, *regs):
        self.circuit.add_register(*regs)

    @property
    def cregs(self):
        return self.circuit.cregs

    def _value(self, target):
        if isinstance(target, ClassicalRegister):
            return sum(self.clbit_value(bit) << i for i, bit in enumerate(target))
        return self.clbit_value(target)

    @contextmanager
    def if_test(self, condition):           #records the if_else block and decides the branch right now from the measured bits
        target, value = condition
        with self.circuit.if_test(condition):
            self._cond.append(self._value(target) == int(value))
            self._active = all(self._cond)
            try:
                yield
            finally:
                self._cond.pop()
                self._active = all(self._cond)

    ######################## read only things, answered by the recorded circuit ########################
    def count_ops(self):
        return self.circuit.count_ops()

    def depth(self, *args, **kwargs):
        return self.circuit.depth(*args, **kwargs)

    def draw(self, *args, **kwargs):
        return self.circuit.draw(*args, **kwargs)


matrix_h = ([[2**(-0.5),2**(-0.5)],[2**(-0.5),-2**(-0.5)]])
h_ideal = UnitaryGate(matrix_h)

matrix_cx = ([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
cx_ideal = UnitaryGate(matrix_cx)       #Erst Target, dann Control Qubit!!

matrix_x = ([[0,1],[1,0]])
x_ideal = UnitaryGate(matrix_x)

matrix_z = ([[1,0],[0,-1]])
z_ideal = UnitaryGate(matrix_z)

matrix_t = ([[1,0],[0,np.exp(1j*(np.pi/4))]])
t_ideal = UnitaryGate(matrix_t)

matrix_tdg = ([[1,0],[0,np.exp(-1j*(np.pi/4))]])
tdg_ideal = UnitaryGate(matrix_tdg)

matrix_ry_p = ([[np.cos(np.pi/8),-np.sin(np.pi/8)],[np.sin(np.pi/8),np.cos(np.pi/8)]])      #Ry(pi/4)
ry_p_ideal = UnitaryGate(matrix_ry_p)                   #ry is noisy now (magic state factory), t_cy() keeps ideal ones
matrix_ry_m = ([[np.cos(np.pi/8),np.sin(np.pi/8)],[-np.sin(np.pi/8),np.cos(np.pi/8)]])      #Ry(-pi/4)
ry_m_ideal = UnitaryGate(matrix_ry_m)

# encoder of the noisy magic state factory, (control, target) in the order of ENC in Leons iqpe_full.py:
# qubit 2 carries the input state, 0, 1, 3 in |+> are the pivots of the X-Stabilizers (same CNOTs as in t_cy())
LEON_ENC = [(2,4), (2,5), (0,2), (0,4), (0,6), (1,2), (1,5), (1,6), (3,4), (3,5), (3,6)]

def parity_values(n):
    return [
        value
        for value in range(2**n)
        if value.bit_count() % 2 == 1
    ]

def gates(qc:QuantumCircuit):
    hmm = dict(qc.count_ops())
    hmm["reset"] = 0
    hmm["measure"] = 0
    hmm["swap"] = 0
    return sum(hmm.values())

def gate_depth_count(qc:QuantumCircuit):
    # hmm = dict(qc.count_ops())
    # # hmm["reset"] = 0
    # # hmm["measure"] = 0
    # hmm["if_else"] = 0
    # hmm["id"] = 0
    # hmm["swap"] = 0
    # return (sum(hmm.values()), qc.depth())

    EXCLUDE = {"reset","id", "swap", "barrier"}  # add "measure", "if_else", ... as needed
    keep = lambda inst: inst.operation.name not in EXCLUDE
    circ = getattr(qc, "circuit", qc)
    return circ.size(filter_function=keep), circ.depth(filter_function=keep)

def convert(bin: str):                  #konvertiert den bitstring in decimal, e.g. 0110 = 0.375
    k = list(bin)
    a = [int(i) for i in k]
    n = 0
    for i in range(len(a)):
        if a[i] == 1:
            n += 1/2**(i+1)
    return n

def avg7_ramsey(iter: int, noise: float, qec = False, k = 1, bias = 0, path = "", denseqec = False):       #only exact angles!  denseqec: QEC after every logical gate (only with qec = True)
    n = 15
    angle = np.linspace(0,1,n+2)
    angle = np.delete(angle, [n+1])
    angle = np.delete(angle, [0])

    a = []
    with open("steane_u2_gridsynth_1e-2.txt".format(path, n), "r") as file:
        for line in file:
            a.append(list(map(str, line.strip().split(","))))
    
    y = 0; howmanyangles = 7
    y_list, bruh1 = [], []
    for _ in range(k):
        for o in range(howmanyangles):
            gatecount = 0; bitstring = ""; rots = []
            start = time.perf_counter()
            for t in range(iter):
                rots = [k*0.5 for k in rots]
                counter = 0
                while True:
                    self = Steane7q(1, 1, noise=noise)
                    self.err = qec
                    self.denseqec = qec and denseqec
                    self.h(pos=0)
                    #############################
                    for _ in range(2**(iter-t-1)):
                        self.cu_ramsey(a[2*o+1])
                    ###############################
                    for l in rots:
                        if l == 0.25:
                            self.sdg(pos=0)
                        if l == 0.125:
                            self.tdg(pos=0)
                    self.h(pos=0)
                    if self.err and not self.denseqec:      #with denseqec the h() above already ended with a QEC cycle
                        self.flagFTec(0)

                    self.readout(pos=0, shots=1, p = noise)
                    gatecount += gates(self.qc)

                    self.countallgates = tuple(map(sum,zip(self.countallgates, gate_depth_count(self.qc))))
                    # avg_SEperQEC = self.SE_counter/self.qec_counter
                    print("Amount of gates in iteration {}: ".format(t), self.countallgates[0], " gates with depth ", self.countallgates[1], " ({} rounds of SE)".format(self.SE_counter))
                    self.close()                    #free the statevector before the next Steane7q is created


                    if self.zeros == 1:
                        bitstring += "0"
                        break
                    if self.ones == 1:
                        bitstring += "1"
                        rots.append(0.5)
                        break
                    counter += 1
                    print("Angle {}, {}% errorrate, Iteration {}: {} Repetition".format(2*o+1, noise*100, t, counter))
                    del self
            bitstring = bitstring[::-1]
            hmm = convert(bitstring)
            diff = min(np.abs(hmm-angle[2*o+1]), 1-np.abs(hmm-angle[2*o+1]))
            y += diff
            elapsed = time.perf_counter() - start
            print("Performance {}for angle {}: {} ({:.2f}s)".format("(QEC) " if qec else "", 2*o+1, diff, elapsed),"\n")
            bruh1.append(diff), y_list.append(diff)
    y = y/(howmanyangles*k)
    arg = 0
    for i in range(len(bruh1)):
        arg += (y-bruh1[i])**2
    sigma = ((1/(k*n))*arg)**0.5
    sigma = sigma/((k*n)**0.5)

    return y_list

# Steane [[7,1,3]] lookup table. Key = 3 bit sub-syndrome of the qecc register, read MSB..LSB.
# Z-Stabilizers  qecc[2]qecc[1]qecc[0]  -> X correction
# X-Stabilizers  qecc[5]qecc[4]qecc[3]  -> Z correction
CORR_7Q = {
    "000": (),    "001": (3,), "010": (1,), "011": (5,),
    "100": (0,),  "101": (4,), "110": (2,), "111": (6,),
}

STABS_7Q = ((0,2,4,6), (1,2,5,6), (3,4,5,6))    #order matches qecc[2],qecc[1],qecc[0] and qecc[5],qecc[4],qecc[3]

def decode_7q(bits: str):
    #classical decoding of a transversal Z readout of one block, bits[j] = qubit j. The Z-Stabilizer syndrome
    #is computed from the bits, E_min(s) flips back one bit and the logical value is the parity of all 7 bits
    syndrome = "".join(str(sum(int(bits[q]) for q in stab) % 2) for stab in STABS_7Q)
    corrected = [int(b) for b in bits]
    for q in CORR_7Q[syndrome]:
        corrected[q] ^= 1
    return sum(corrected) % 2

# Flag error sets E(g_i) of the 1-flag circuits in flagsyndrome(), needed for case 3 of the Flag 1-FTEC
# Protocol. Key = the 6 bit qecc slice of the following unflagged syndrome measurement, value = the qubits
# the flagged fault hit. flags[0..2] are the Z-Stabilizer circuits (Z errors on the data), flags[3..5] the
# X-Stabilizer circuits (X errors). Entries that agree with E_min(s) up to a stabilizer are left out and
# fall through to CORR_7Q, as in the "otherwise apply E_min(s)" of the protocol.
CORR_FLAG_7Q = {
    0: {"010000": (4,6),   "100000": (2,4,6), "111000": (6,)},      #C(Z{0,2,4,6})
    1: {"010000": (2,5,6), "100000": (5,6),   "111000": (6,)},      #C(Z{1,2,5,6})
    2: {"001000": (4,5,6), "100000": (5,6),   "111000": (6,)},      #C(Z{3,4,5,6})
    3: {"000010": (4,6),   "000100": (2,4,6), "000111": (6,)},      #C(X{0,2,4,6})
    4: {"000010": (2,5,6), "000100": (5,6),   "000111": (6,)},      #C(X{1,2,5,6})
    5: {"000001": (4,5,6), "000100": (5,6),   "000111": (6,)},      #C(X{3,4,5,6})
}

# Hook errors of the 1-flag circuits in flagsyndrome() for the Chao-Reichardt decoding in flagFTec(), as in Leons
# iqpe_full.py. Stabilizer i is measured as d0, flag, d1, d2, flag, d3 with (d0,d1,d2,d3) = STABS_7Q[i], so the only
# weight-2 error a single flagged fault leaves on the data is on (d2,d3). Everything else it can leave has weight 1
# up to a stabilizer and is handled by E_min(s). Same hooks for the Z-Stabilizer circuits (Z errors) and the
# X-Stabilizer circuits (X errors). HOOK_SYN_7Q = their 3 bit syndrome, same key format as CORR_7Q.
HOOK_7Q = [stab[2:] for stab in STABS_7Q]
HOOK_SYN_7Q = ["".join(str(len(set(hook) & set(stab)) % 2) for stab in STABS_7Q) for hook in HOOK_7Q]

# X correction after a fired |0_L> verification flag in __init__ (deterministic FT preparation, no repetition).
# Key = Z-Stabilizer syndrome qecc[2]qecc[1]qecc[0] of a following non-flag syndrome measurement. Found by enumerating
# every single fault of the encoder + verification: a fired flag leaves either an error that E_min(s) removes, or one
# of the two weight-2 errors below, which E_min(s) would turn into a logical X. All other syndromes --> E_min(s).
# Only valid for the CNOT order of the encoder in __init__!
PREP_FLAG_CORR_7Q = {"001": (1,5), "010": (4,6)}

class Steane7q:
    def __init__(self, n: int, magic = 1, noise = 0):
        self.n = n

        self.zeros = 0
        self.ones = 0
        self.preselected = 0
        self.post = 0
        self.err = False
        self.denseqec = False               #True: QEC cycle after every logical gate except X/Z, see _dense_qec()
        self.qec_counter = 0
        self.SE_counter = 0
        self.magiccounter = 0
        self.magic_rejects = 0              #rejected attempts of the magic state factory in _prep_magic_A()

        self.preselection_flag = False      #stays False, a fired initialization flag is corrected in _verify_prep()

        self.classical_ec = False
        self.postselection = True

        self.countallgates = (0,0)

        self.qc = None
        self.noise_model = self.__noise_model__(noise,0)    #NOTE: noise acts on the gates applied after this assignment
                                                            #(in steane_ftec_leon.py it acted on the whole segment at simulation time)

        qr = QuantumRegister(7*(n+magic)+2,"q")
        cbits = ClassicalRegister(3, "c")
        self.cbits = cbits

        self.qc = OneStateCircuit(qr, cbits, noise_model=self.noise_model)     #gates are applied immediately to the one statevector of this object

        anc = self.qc.num_qubits - 1

        for i in range(7*n):
            self.qc.id(i)

        for i in range(n):
            self.qc.h(1+7*i)
            self.qc.h(2+7*i)
            self.qc.h(3+7*i)

            self.qc.cx(1+7*i,0+7*i)
            self.qc.cx(3+7*i,5+7*i)

            self.qc.cx(2+7*i,6+7*i)

            self.qc.cx(1+7*i,4+7*i)

            self.qc.cx(2+7*i,0+7*i)
            self.qc.cx(3+7*i,6+7*i)

            self.qc.cx(1+7*i,5+7*i)

            self.qc.cx(6+7*i,4+7*i)

            self.qc.reset(anc)                  #otherwise block i+1 inherits the measured flag of block i
            self.qc.cx(0+7*i,anc)
            self.qc.cx(5+7*i,anc)
            self.qc.cx(6+7*i,anc)

            self.qc.id(anc)
            self.qc.measure(anc,cbits[i+1])

        self.qecc = ClassicalRegister(6)
        self.qc.add_register(self.qecc)

        self._verify_prep()

    @property
    def noise_model(self):
        return self._noise_model

    @noise_model.setter
    def noise_model(self, noise_model):     #keep the Pauli noise of the statevector simulation in sync
        self._noise_model = noise_model
        if getattr(self, "qc", None) is not None:
            self.qc.set_noise_model(noise_model)

    def close(self):                        #free the statevector (call this before creating the next Steane7q)
        self.qc.close()

    def __noise_model__(self, p: float, bias: float):
        p_x, p_z = 0, 0
        if bias > 0:
            p_x += (bias/(1+bias))*p
            p_z += p - p_x
        elif bias < 0:
            p_z += (np.abs(bias)/(1+np.abs(bias)))*p
            p_x += p - p_z
        else:
            p_x += p/2
            p_z += p/2
        noise_model = NoiseModel()
        p_error = pauli_error([["X",p_x],["I",1-p],["Z",p_z]])
        p_error_2 = pauli_error([["XI",p_x/2],["IX",p_x/2],["II",1-p],["ZI",p_z/2],["IZ",p_z/2]])
        p_error_3 = pauli_error([["XII",p_x/3],["IXI",p_x/3],["IIX",p_x/3],["III",1-p],["ZII",p_z/3],["IZI",p_z/3],["IIZ",p_z/3]])
        noise_model.add_all_qubit_quantum_error(p_error, ['x', "z", 'h', "s", "sdg", "t", "tdg", 'id',"rx","ry"])  # Apply to single-qubit gates
        noise_model.add_all_qubit_quantum_error(p_error_2, ['cx'])  # Apply to 2-qubit gates
        noise_model.add_all_qubit_quantum_error(p_error_3, ['ccx'])  # Apply to 3-qubit gates
        return noise_model
    
    def _dense_qec(self, *pos):
        #QEC cycle after a logical gate if self.denseqec. Not on the magic block (pos = self.n), it is not a logical
        #qubit and is measured transversally + decoded right after anyway.
        if self.denseqec:
            for p in pos:
                if p < self.n:
                    self.flagFTec(pos=p)

    def id(self, pos: int):
        for i in range(7):
            self.qc.id(i+7*pos)

    def x(self, pos: int):
        self.qc.x(0+7*pos)
        self.qc.x(1+7*pos)
        self.qc.x(2+7*pos)

    def z(self, pos: int):
        self.qc.z(0+7*pos)
        self.qc.z(1+7*pos)
        self.qc.z(2+7*pos)

    def h(self, pos: int):
        for i in range(7):
            self.qc.h(i+7*pos)
        self._dense_qec(pos)

    def s(self, pos: int):
        for i in range(7):
            self.qc.sdg(i+7*pos)
        self._dense_qec(pos)

    def cz(self, control: int, target: int):
        self.h(pos=control)
        self.cnot(control=target, target=control)
        self.h(pos=control)

    def cnot(self, control: int, target: int):
        for i in range(7):
            self.qc.cx(i+7*control, i+7*target)
        self._dense_qec(control, target)

    def sdg(self, pos: int):
        for i in range(7):
            self.qc.s(i+7*pos)
        self._dense_qec(pos)

    def _prep_magic_A(self):
        #FT magic state |A_L> = T_L|+_L> with noisy gates, magic_prep() in Leons iqpe_full.py:
        # 1. non-FT encoding of |H_L> (H eigenstate): Ry(pi/4) on the input qubit 2, H on the pivots 0,1,3, LEON_ENC
        # 2. flagged measurement of the logical Hadamard H_L (transversal): anc = A in |+>, controlled-H on every qubit
        #    as ry(pi/4) . CX . ry(-pi/4), flag ancc = F coupled after qubit 0 and 5
        # 3. flagged syndrome round on the magic block (one statevector shot as in _flag_round())
        #accepted only if A, F, all syndrome bits and all flags are 0, otherwise ONLY the magic block is prepared again
        #(the data block is untouched). Then transversal S^dg_L and H_L turn |H_L> into |A_L>.
        anc = self.qc.num_qubits - 1
        ancc = anc - 1
        m = 7*self.n
        while True:
            for i in range(7):
                self.qc.reset(i+m)
            self.qc.ry(np.pi/4, 2+m)
            for i in (0, 1, 3):
                self.qc.h(i+m)
            for c, t in LEON_ENC:
                self.qc.cx(c+m, t+m)
            ##############################flagged measurement of H_L######################################
            self.qc.reset(anc), self.qc.reset(ancc)
            self.qc.h(anc)
            for j in range(7):
                self.qc.ry(np.pi/4, j+m)
                self.qc.cx(anc, j+m)
                self.qc.ry(-np.pi/4, j+m)
                if j in (0, 5):
                    self.qc.cx(anc, ancc)
            verify = ClassicalRegister(2)
            self.qc.add_register(verify)
            self.qc.h(anc)
            self.qc.id(anc), self.qc.id(ancc)
            self.qc.measure(anc, verify[0]), self.qc.measure(ancc, verify[1])
            ##############################flagged syndrome round + accept/reject##############################
            flags, syndrome, bitstring, result = self._flag_round(pos=self.n)
            accepted = (self._creg_bits(bitstring, verify) + flags + syndrome).count("1") == 0      #before reset_qec()
            self.reset_qec(result)
            if accepted:
                break
            self.magic_rejects += 1
        for i in range(7):
            self.qc.s(i+m)                      #S^dg_L as in sdg()
        for i in range(7):
            self.qc.h(i+m)

    def _prep_magic_A_ideal(self):
        #OLD, not used: magic state |A_L> = T_L|+_L> on the magic block, ideal (noiseless) like the |H_L> preparation
        #in t_cy(): T|+> on the input qubit 2 of the same ideal encoder
        for i in range(7):
            self.qc.reset(i+7*self.n)

        self.qc.append(h_ideal,[0+7*self.n])
        self.qc.append(h_ideal,[1+7*self.n])
        self.qc.append(h_ideal,[2+7*self.n])
        self.qc.append(t_ideal,[2+7*self.n])
        self.qc.append(h_ideal,[3+7*self.n])

        self.qc.append(cx_ideal, [4+7*self.n, 2+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 0+7*self.n])
        self.qc.append(cx_ideal, [5+7*self.n, 3+7*self.n])
        self.qc.append(cx_ideal, [5+7*self.n, 2+7*self.n])
        self.qc.append(cx_ideal, [4+7*self.n, 0+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 1+7*self.n])
        self.qc.append(cx_ideal, [2+7*self.n, 0+7*self.n])
        self.qc.append(cx_ideal, [5+7*self.n, 1+7*self.n])
        self.qc.append(cx_ideal, [2+7*self.n, 1+7*self.n])
        self.qc.append(cx_ideal, [4+7*self.n, 3+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 3+7*self.n])

    def t(self, pos: int):
        #T by magic state teleportation as gate_t() in Leons iqpe_full.py: transversal CX data --> |A_L>, transversal
        #Z readout of the magic block (decoded), S_L if the outcome is 1 (S T^dg = T). Only 1-2 transversal layers on
        #the data block before the QEC cycle, the basis changes of t_cy() act on the magic state instead.
        self.magiccounter += 1
        self._prep_magic_A()
        for i in range(7):
            self.qc.cx(i+7*pos, i+7*self.n)
        if self._measure_magic() == 1:
            for i in range(7):
                self.qc.sdg(i+7*pos)            #S_L as in s(), raw gates --> T stays one logical gate for denseqec
        if self.err:
            self.flagFTec(pos=pos)

    def tdg(self, pos: int):
        #T^dg = S^dg T with the same teleportation: outcome 0 --> T|psi>, apply S^dg_L, outcome 1 --> already T^dg|psi>
        #(Leon applies S and then S^dg for outcome 1, they cancel)
        self.magiccounter += 1
        self._prep_magic_A()
        for i in range(7):
            self.qc.cx(i+7*pos, i+7*self.n)
        if self._measure_magic() == 0:
            for i in range(7):
                self.qc.s(i+7*pos)              #S^dg_L as in sdg()
        if self.err:
            self.flagFTec(pos=pos)

    def t_cy(self, pos: int):
        #OWN approach (before Leons gadget): |H_L> magic state, injected via a controlled-Y, conjugated with H Sdg H / H S H
        #on the data block --> ~10 transversal layers on the data before the QEC cycle
        self.magiccounter += 1
        self.h(pos=pos)
        self.sdg(pos=pos)
        self.h(pos=pos)
        # state_inj = ClassicalRegister(1)
        # self.qc.add_register(state_inj)

        anc = self.qc.num_qubits - 1
        ancc = anc - 1

        for i in range(7):
            self.qc.reset(i+7*self.n)

        self.qc.append(h_ideal,[0+7*self.n])
        self.qc.append(h_ideal,[1+7*self.n])
        self.qc.append(ry_p_ideal,[2+7*self.n])
        self.qc.append(h_ideal,[3+7*self.n])

        self.qc.append(cx_ideal, [4+7*self.n, 2+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 0+7*self.n])
        
        self.qc.append(cx_ideal, [5+7*self.n, 3+7*self.n])

        self.qc.append(cx_ideal, [5+7*self.n, 2+7*self.n])

        self.qc.append(cx_ideal, [4+7*self.n, 0+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 1+7*self.n])

        self.qc.append(cx_ideal, [2+7*self.n, 0+7*self.n])

        self.qc.append(cx_ideal, [5+7*self.n, 1+7*self.n])

        self.qc.append(cx_ideal, [2+7*self.n, 1+7*self.n])
        self.qc.append(cx_ideal, [4+7*self.n, 3+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 3+7*self.n])
        #################################Controlled Hadamards##########################################
        self.qc.reset(ancc)
        self.qc.append(h_ideal,[ancc])
        for i in range(7):
            self.qc.append(ry_m_ideal,[6-i+self.n*7])
            self.qc.cz(ancc,6-i+self.n*7)
            self.qc.append(ry_p_ideal,[6-i+self.n*7])
        self.qc.append(h_ideal,[ancc])
        # self.qc.measure(ancc, state_inj[0])
        ########################Controlled-Y Gate####################################################
        self.sdg(pos=pos)
        for i in range(7):
            self.qc.cx(i+7*self.n,i+7*pos)
        self.s(pos=pos)
        #############################Measure logical state of the magic state for state injection#############################
        self.sdg(pos=self.n)
        self.h(pos=self.n)
        outcome = self._measure_magic()
        #################################Apply conditioned Ry(pi/2) onto the Target###########################
        if outcome == 1:
            for i in range(7):
                self.qc.h(i+7*pos)
            for i in range(3):
                self.qc.x(i+7*pos)
        self.h(pos=pos)
        self.s(pos=pos)
        self.h(pos=pos)
        if self.err and not self.denseqec:      #with denseqec the h() above already ended with a QEC cycle
            self.flagFTec(pos=pos)

    def t_cheat(self, pos: int):
        self.qc.cx(0+7*pos, 2+7*pos)
        self.qc.cx(1+7*pos, 2+7*pos)
        self.qc.t(2+7*pos)
        self.qc.cx(0+7*pos, 2+7*pos)
        self.qc.cx(1+7*pos, 2+7*pos)

    def tdg_cheat(self, pos: int):
        self.qc.cx(0+7*pos, 2+7*pos)
        self.qc.cx(1+7*pos, 2+7*pos)
        self.qc.tdg(2+7*pos)
        self.qc.cx(0+7*pos, 2+7*pos)
        self.qc.cx(1+7*pos, 2+7*pos)

    def tdg_cy(self, pos: int):
        #OWN approach (before Leons gadget), see t_cy()
        self.magiccounter += 1
        self.h(pos=pos)
        self.sdg(pos=pos)
        self.h(pos=pos)
        # state_inj = ClassicalRegister(1)
        # self.qc.add_register(state_inj)

        anc = self.qc.num_qubits - 1
        ancc = anc - 1

        for i in range(7):
            self.qc.reset(i+7*self.n)

        self.qc.append(h_ideal,[0+7*self.n])
        self.qc.append(h_ideal,[1+7*self.n])
        self.qc.append(ry_p_ideal,[2+7*self.n])
        self.qc.append(h_ideal,[3+7*self.n])

        self.qc.append(cx_ideal, [4+7*self.n, 2+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 0+7*self.n])
        
        self.qc.append(cx_ideal, [5+7*self.n, 3+7*self.n])

        self.qc.append(cx_ideal, [5+7*self.n, 2+7*self.n])

        self.qc.append(cx_ideal, [4+7*self.n, 0+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 1+7*self.n])

        self.qc.append(cx_ideal, [2+7*self.n, 0+7*self.n])

        self.qc.append(cx_ideal, [5+7*self.n, 1+7*self.n])

        self.qc.append(cx_ideal, [2+7*self.n, 1+7*self.n])
        self.qc.append(cx_ideal, [4+7*self.n, 3+7*self.n])
        self.qc.append(cx_ideal, [6+7*self.n, 3+7*self.n])
        #################################Controlled Hadamards##########################################
        self.qc.reset(ancc)
        self.qc.append(h_ideal,[ancc])
        for i in range(7):
            self.qc.append(ry_m_ideal,[6-i+self.n*7])
            self.qc.cz(ancc,6-i+self.n*7)
            self.qc.append(ry_p_ideal,[6-i+self.n*7])
        self.qc.append(h_ideal,[ancc])
        # self.qc.measure(ancc, state_inj[0])
        ########################Controlled-Y Gate####################################################
        self.sdg(pos=pos)
        for i in range(7):
            self.qc.cx(i+7*self.n,i+7*pos)
        self.s(pos=pos)
        #############################Measure logical state of the magic state for state injection#############################
        self.sdg(pos=self.n)
        self.h(pos=self.n)
        outcome = self._measure_magic()
        #################################Apply conditioned Ry(pi/2) onto the Target###########################
        if outcome == 0:
            for i in range(3):
                self.qc.x(i+7*pos)
            for i in range(7):
                self.qc.h(i+7*pos)
        self.h(pos=pos)
        self.s(pos=pos)
        self.h(pos=pos)
        if self.err and not self.denseqec:      #with denseqec the h() above already ended with a QEC cycle
            self.flagFTec(pos=pos)

    def cs(self, control: int, target: int):
        self.t(pos=control)
        self.t(pos=target)
        self.cnot(control=control, target=target)
        self.tdg(pos=target)
        self.cnot(control=control, target=target)

    def u2(self, pos: int, gate: list):
        for i in gate:
            if i == "S":
                self.s(pos=pos)
            elif i == "T":
                self.t(pos=pos)
            elif i == "H":
                self.h(pos=pos)
            elif i == "Z":
                self.z(pos=pos)
            elif i == "X":
                self.x(pos=pos)
            else:
                print("MISSING GATE: ", i)
            
    def cu_ramsey(self, gate: list):
        self.u2(0, gate=gate)

    def qec_ft(self, pos: int):
        self.qec_counter += 1
        flags = ClassicalRegister(6)
        self.qc.add_register(flags)
        anc = self.qc.num_qubits - 1
        ancc = anc - 1
        self.qc.reset(anc), self.qc.reset(ancc)
        ##################################Z-Stabilizers##########################################
        self.qc.h(ancc)
        self.qc.cx(0+7*pos, anc)
        self.qc.cx(ancc,anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(ancc,anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[2]), self.qc.measure(ancc, flags[0])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(ancc)
        self.qc.cx(1+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[1]), self.qc.measure(ancc, flags[1])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(ancc)
        self.qc.cx(3+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[0]), self.qc.measure(ancc, flags[2])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)
        ##################################X-Stabilizers##############################################
        self.qc.h(anc)
        self.qc.cx(anc, 0+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[5]), self.qc.measure(ancc, flags[3])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(anc)
        self.qc.cx(anc, 1+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[4]), self.qc.measure(ancc, flags[4])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(anc)
        self.qc.cx(anc, 3+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[3]), self.qc.measure(ancc, flags[5])
        self.qc.reset(anc), self.qc.reset(ancc)
        ##################################Bitflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 0
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(0+7*pos)

        with self.qc.if_test((self.qecc[0],0)):             #qbit 1
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(1+7*pos)
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 2
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(2+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 3
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(3+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 4
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(4+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 5
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(5+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 6
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(6+7*pos)

        ##################################Phaseflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 0
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(0+7*pos)

        with self.qc.if_test((self.qecc[3],0)):             #qbit 1
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(1+7*pos)
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 2
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(2+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 3
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(3+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 4
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(4+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 5
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(5+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 6
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(6+7*pos)

################################# Neues FTQEC Procol based on arxiv:1708.02246, page 5, "Flag 1-FTEC Protocol" ##########################
    def flagsyndrome(self, pos: int):
        flags = ClassicalRegister(6)
        self.qc.add_register(flags)
        anc = self.qc.num_qubits - 1
        ancc = anc - 1
        self.qc.reset(anc), self.qc.reset(ancc)
        ##################################Z-Stabilizers##########################################
        self.qc.h(ancc)
        self.qc.cx(0+7*pos, anc)
        self.qc.cx(ancc,anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(ancc,anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[2]), self.qc.measure(ancc, flags[0])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(ancc)
        self.qc.cx(1+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[1]), self.qc.measure(ancc, flags[1])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(ancc)
        self.qc.cx(3+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(ancc, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc), self.qc.h(ancc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[0]), self.qc.measure(ancc, flags[2])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)
        ##################################X-Stabilizers##############################################
        self.qc.h(anc)
        self.qc.cx(anc, 0+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[5]), self.qc.measure(ancc, flags[3])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(anc)
        self.qc.cx(anc, 1+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[4]), self.qc.measure(ancc, flags[4])
        self.qc.reset(anc), self.qc.reset(ancc)
        self.qc.id(anc), self.qc.id(ancc)

        self.qc.h(anc)
        self.qc.cx(anc, 3+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, ancc)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc), self.qc.id(ancc)
        self.qc.measure(anc, self.qecc[3]), self.qc.measure(ancc, flags[5])
        self.qc.reset(anc), self.qc.reset(ancc)

        return flags

    def reset_qec(self, result = None):     #result is not needed anymore (kept so old calls still work)
        #same circuit bookkeeping as before: new segment with cbits + qecc (all other registers dropped, all clbits fresh),
        #the one statevector is untouched
        self.qc.restart_segment(self.cbits, self.qecc)      #same register as in __init__, otherwise the
                                                            #classical layout shifts and readout() misslices

    def _creg_bits(self, bitstring: str, creg):
        #the counts bitstring lists the classical registers in reverse order of when they were added,
        #so the position of a register depends on how many registers the circuit currently has
        start = 0
        for reg in reversed(self.qc.cregs):
            if reg == creg:                     #qiskit rebuilds the register objects, so compare by name/size
                return bitstring[start:start+reg.size]
            start += reg.size
        return None

    def _flag_round(self, pos: int):
        #one round of syndrome extraction with the 1-flag circuits --> (flags, syndrome, bitstring, None)
        #(the last entry used to be the Aer result, the bits are now read directly from the one statevector)
        flags = self.flagsyndrome(pos=pos); self.SE_counter += 1
        self.countallgates = tuple(map(sum,zip(self.countallgates,gate_depth_count(self.qc))))

        bitstring = self.qc.bitstring()             #same string as the one key of the 1-shot counts

        return self._creg_bits(bitstring, flags), self._creg_bits(bitstring, self.qecc), bitstring, None

    def _verify_prep(self):
        #deterministic FT |0_L> preparation: read the verification flags of __init__ (already measured on the one
        #statevector). If the flag of block i fired, its syndrome is measured once more with the non-flag circuits and
        #PREP_FLAG_CORR_7Q / E_min(s) is applied, instead of discarding the run.
        self.countallgates = tuple(map(sum,zip(self.countallgates,gate_depth_count(self.qc))))

        bitstring = self.qc.bitstring()
        flags = self._creg_bits(bitstring, self.cbits)[::-1]      #before reset_qec(); flags[i+1] = flag of block i
        self.reset_qec()

        for i in range(self.n):
            if flags[i+1] == "1":
                syndrome = self.syndrome(pos=i)[3:6]                #Z-Stabilizers --> X errors, Z errors are harmless on |0_L>
                for q in PREP_FLAG_CORR_7Q.get(syndrome, CORR_7Q[syndrome]):
                    self.qc.x(q+7*i)

    def _measure_magic(self):
        #transversal readout of the magic block (already rotated into the Z basis) for the state injection. The 7 bits
        #are measured on the one statevector and decoded classically, the post-measurement state simply stays where it
        #is --> returns the decoded logical outcome
        magic = ClassicalRegister(7)
        self.qc.add_register(magic)
        for i in range(7):
            self.qc.id(i+7*self.n)
            self.qc.measure(i+7*self.n, magic[6-i])     #magic[6-i] so that the bitstring reads qubit 0..6, as in readout()
        self.countallgates = tuple(map(sum,zip(self.countallgates,gate_depth_count(self.qc))))

        bitstring = self.qc.bitstring()

        outcome = decode_7q(self._creg_bits(bitstring, magic))     #before reset_qec(), which drops the magic register
        self.reset_qec()
        return outcome

    def syndrome(self, pos: int):
        #unflagged syndrome measurement, measure only. The outcome is read out classically (so it can be
        #fed into a lookup table) instead of being corrected in the circuit like in qec().
        self.SE_counter += 1 
        anc = self.qc.num_qubits - 1
        self.qc.reset(anc)
        ##################################Z-Stabilizers##########################################
        for bit, stab in zip((2,1,0), STABS_7Q):
            for q in stab:
                self.qc.cx(q+7*pos, anc)
            self.qc.id(anc)
            self.qc.measure(anc, self.qecc[bit])
            self.qc.reset(anc)
            self.qc.id(anc)
        ##################################X-Stabilizers##############################################
        for bit, stab in zip((5,4,3), STABS_7Q):
            self.qc.h(anc)
            for q in stab:
                self.qc.cx(anc, q+7*pos)
            self.qc.h(anc)
            self.qc.id(anc)
            self.qc.measure(anc, self.qecc[bit])
            self.qc.reset(anc)
            self.qc.id(anc)
            
        self.countallgates = tuple(map(sum,zip(self.countallgates,gate_depth_count(self.qc))))

        bitstring = self.qc.bitstring()             #the syndrome was already measured on the one statevector, just read it
        syndrome = self._creg_bits(bitstring, self.qecc)
        self.reset_qec()

        return syndrome

    def correct_7q(self, syndrome: str, pos: int):
        #E_min(s). syndrome = the 6 bit qecc slice:  qecc[5]qecc[4]qecc[3] | qecc[2]qecc[1]qecc[0]
        for q in CORR_7Q[syndrome[3:6]]:                #Z-Stabilizers --> X errors
            self.qc.x(q+7*pos)
        for q in CORR_7Q[syndrome[0:3]]:                #X-Stabilizers --> Z errors
            self.qc.z(q+7*pos)

    def flagcorrect(self, flags: str, pos: int):
        #3.Case of the protocol: a circuit C(g_i) flagged, so the syndrome is measured again with the
        #non-flag circuits. If the outcome s matches an element E of the flag error set E(g_i) that
        #element is applied, otherwise E_min(s).
        flag_i = len(flags)-1 - flags.index("1")        #the flags slice is printed high bit first
        syndrome = self.syndrome(pos=pos)

        qubits = CORR_FLAG_7Q[flag_i].get(syndrome)
        if qubits is None:
            self.correct_7q(syndrome, pos=pos)
            return
        for q in qubits:
            if flag_i < 3:
                self.qc.z(q+7*pos)                      #Z-Stabilizer circuits flag on Z errors
            else:
                self.qc.x(q+7*pos)                      #X-Stabilizer circuits flag on X errors

    def correct_flagged(self, syndrome: str, flags: str, pauli: str, pos: int):
        #decoding of one error type, as correct() in Leons iqpe_full.py. syndrome = 3 bit sub-syndrome (CORR_7Q key),
        #flags[i] = flag of the circuit of STABS_7Q[i] that causes this error type. E_min(s), unless circuit i flagged
        #and s is the syndrome of its hook, then the hook is applied instead.
        qubits = CORR_7Q[syndrome]
        for i in range(3):
            if flags[i] == "1" and syndrome == HOOK_SYN_7Q[i]:
                qubits = HOOK_7Q[i]
        for q in qubits:
            if pauli == "x":
                self.qc.x(q+7*pos)
            else:
                self.qc.z(q+7*pos)

    def flagFTec(self, pos: int):
        #Chao-Reichardt flag QEC for the [[7,1,3]] code (arxiv:1705.02329), as qec() in Leons iqpe_full.py:
        #one round with the 1-flag circuits. If all six syndrome bits and all six flags are trivial nothing is done.
        #Otherwise the syndrome is measured again with the non-flag circuits and X and Z errors are decoded separately,
        #the flags of the first round tell the hook errors apart from E_min(s).
        flags, syndrome_r1, bitstring, result = self._flag_round(pos=pos)
        self.reset_qec(result); self.qec_counter += 1

        if flags.count("1") == 0 and syndrome_r1.count("1") == 0:
            return

        syndrome = self.syndrome(pos=pos)
        flags = flags[::-1]                         #the slice is printed MSB first --> flags[i] = flags register bit i
        self.correct_flagged(syndrome[0:3], flags[0:3], "z", pos=pos)     #X-Stabilizers + flags of the Z-Stabilizer circuits --> Z errors
        self.correct_flagged(syndrome[3:6], flags[3:6], "x", pos=pos)     #Z-Stabilizers + flags of the X-Stabilizer circuits --> X errors

    def flagFTec_cb(self, pos: int):
        #OLD version, kept for comparison, flagFTec() is the one that is used.
        #based on https://arxiv.org/pdf/1708.02246 , protocol on page 5, "Flag 1-FTEC Protocol"  --> no need of postselection, but we need statevector simulation for classical decoding
        #The protocol repeats the flagged syndrome measurement until case 1, 2 or 3 applies. After the
        #second round one of the three always applies, so two flagged rounds are enough.

        flags_r1, syndrome_r1, bitstring, result = self._flag_round(pos=pos)

        if flags_r1.count("1") != 0:            #3.Case, falls direkt geflagged wird
            self.reset_qec(result)
            self.flagcorrect(flags_r1, pos=pos)
            return

        preselection = self._creg_bits(bitstring, self.cbits)
        if preselection is not None:            #cbits, one bit for each logical qubit
            #cbits[0] is NOT an initialization flag (it used to hold the state injection outcome, now unused).
            #The flags sit in cbits[1..n], and the slice is printed MSB first.
            if preselection[:-1].count("1") != 0:
                self.preselection_flag = True               
                self.reset_qec(result)                      #trotzdem zuruecksetzen, sonst bleibt das save_statevector("psi") im Circuit
                return 

        self.reset_qec(result)

        flags_r2, syndrome_r2, bitstring, result = self._flag_round(pos=pos)

        self.reset_qec(result)

        #3.Case: a circuit C(g_i) flagged --> non-flag syndrome measurement + flag error set E(g_i)
        if flags_r2.count("1") != 0:
            self.flagcorrect(flags_r2, pos=pos)
        #1.Case: no flags and the syndrome was repeated twice in a row --> E_min(s)
        elif syndrome_r1 == syndrome_r2:
            self.correct_7q(syndrome_r2, pos=pos)
        #2.Case: no flags but the two syndromes differ --> non-flag syndrome measurement + E_min(s)
        else:
            self.qec(pos=pos)

#######################################################################################################################################

    def qec(self, pos: int):
        self.qec_counter += 1
        anc = self.qc.num_qubits - 1
        self.qc.reset(anc)
        ##################################Z-Stabilizers##########################################
        self.qc.cx(0+7*pos, anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[2])
        self.qc.reset(anc)
        self.qc.id(anc)

        self.qc.cx(1+7*pos, anc)
        self.qc.cx(2+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[1])
        self.qc.reset(anc)
        self.qc.id(anc)

        self.qc.cx(3+7*pos, anc)
        self.qc.cx(4+7*pos, anc)
        self.qc.cx(5+7*pos, anc)
        self.qc.cx(6+7*pos, anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[0])
        self.qc.reset(anc)
        self.qc.id(anc)
        ##################################X-Stabilizers##############################################
        self.qc.h(anc)
        self.qc.cx(anc, 0+7*pos)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[5])
        self.qc.reset(anc)
        self.qc.id(anc)

        self.qc.h(anc)
        self.qc.cx(anc, 1+7*pos)
        self.qc.cx(anc, 2+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[4])
        self.qc.reset(anc)
        self.qc.id(anc)

        self.qc.h(anc)
        self.qc.cx(anc, 3+7*pos)
        self.qc.cx(anc, 4+7*pos)
        self.qc.cx(anc, 5+7*pos)
        self.qc.cx(anc, 6+7*pos)
        self.qc.h(anc)

        self.qc.id(anc)
        self.qc.measure(anc, self.qecc[3])
        self.qc.reset(anc)
        ##################################Bitflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 0
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(0+7*pos)

        with self.qc.if_test((self.qecc[0],0)):             #qbit 1
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(1+7*pos)
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 2
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(2+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 3
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(3+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 4
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(4+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 5
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.x(5+7*pos)
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 6
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.x(6+7*pos)

        ##################################Phaseflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 0
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(0+7*pos)

        with self.qc.if_test((self.qecc[3],0)):             #qbit 1
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(1+7*pos)
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 2
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(2+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 3
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(3+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 4
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(4+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 5
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.z(5+7*pos)
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 6
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.z(6+7*pos)

    def qec_ideal(self, pos: int):
        self.qec_counter += 1
        anc = self.qc.num_qubits - 1
        self.qc.reset(anc)
        ##################################Z-Stabilizers##########################################
        self.qc.append(cx_ideal, [anc, 0+7*pos])
        self.qc.append(cx_ideal, [anc, 2+7*pos])
        self.qc.append(cx_ideal, [anc, 4+7*pos])
        self.qc.append(cx_ideal, [anc, 6+7*pos])

        self.qc.measure(anc, self.qecc[2])
        self.qc.reset(anc)

        self.qc.append(cx_ideal, [anc, 1+7*pos])
        self.qc.append(cx_ideal, [anc, 2+7*pos])
        self.qc.append(cx_ideal, [anc, 5+7*pos])
        self.qc.append(cx_ideal, [anc, 6+7*pos])

        self.qc.measure(anc, self.qecc[1])
        self.qc.reset(anc)

        self.qc.append(cx_ideal, [anc, 3+7*pos])
        self.qc.append(cx_ideal, [anc, 4+7*pos])
        self.qc.append(cx_ideal, [anc, 5+7*pos])
        self.qc.append(cx_ideal, [anc, 6+7*pos])

        self.qc.measure(anc, self.qecc[0])
        self.qc.reset(anc)
        ##################################X-Stabilizers##############################################
        self.qc.append(h_ideal, [anc])
        self.qc.append(cx_ideal, [0+7*pos, anc])
        self.qc.append(cx_ideal, [2+7*pos, anc])
        self.qc.append(cx_ideal, [4+7*pos, anc])
        self.qc.append(cx_ideal, [6+7*pos, anc])
        self.qc.append(h_ideal, [anc])

        self.qc.measure(anc, self.qecc[5])
        self.qc.reset(anc)

        self.qc.append(h_ideal, [anc])
        self.qc.append(cx_ideal, [1+7*pos, anc])
        self.qc.append(cx_ideal, [2+7*pos, anc])
        self.qc.append(cx_ideal, [5+7*pos, anc])
        self.qc.append(cx_ideal, [6+7*pos, anc])
        self.qc.append(h_ideal, [anc])

        self.qc.measure(anc, self.qecc[4])
        self.qc.reset(anc)

        self.qc.append(h_ideal, [anc])
        self.qc.append(cx_ideal, [3+7*pos, anc])
        self.qc.append(cx_ideal, [4+7*pos, anc])
        self.qc.append(cx_ideal, [5+7*pos, anc])
        self.qc.append(cx_ideal, [6+7*pos, anc])
        self.qc.append(h_ideal, [anc])

        self.qc.measure(anc, self.qecc[3])
        self.qc.reset(anc)
        ##################################Bitflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 0
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.append(x_ideal, [0+7*pos])

        with self.qc.if_test((self.qecc[0],0)):             #qbit 1
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.append(x_ideal, [1+7*pos])
        
        with self.qc.if_test((self.qecc[0],0)):             #qbit 2
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.append(x_ideal, [2+7*pos])
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 3
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.append(x_ideal, [3+7*pos])
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 4
            with self.qc.if_test((self.qecc[1],0)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.append(x_ideal, [4+7*pos])
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 5
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],0)):
                    self.qc.append(x_ideal, [5+7*pos])
        
        with self.qc.if_test((self.qecc[0],1)):             #qbit 6
            with self.qc.if_test((self.qecc[1],1)):
                with self.qc.if_test((self.qecc[2],1)):
                    self.qc.append(x_ideal, [6+7*pos])

        ##################################Phaseflip Error correction##############################################
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 0
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.append(z_ideal, [0+7*pos])

        with self.qc.if_test((self.qecc[3],0)):             #qbit 1
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.append(z_ideal, [1+7*pos])
        
        with self.qc.if_test((self.qecc[3],0)):             #qbit 2
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.append(z_ideal, [2+7*pos])
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 3
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.append(z_ideal, [3+7*pos])
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 4
            with self.qc.if_test((self.qecc[4],0)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.append(z_ideal, [4+7*pos])
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 5
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],0)):
                    self.qc.append(z_ideal, [5+7*pos])
        
        with self.qc.if_test((self.qecc[3],1)):             #qbit 6
            with self.qc.if_test((self.qecc[4],1)):
                with self.qc.if_test((self.qecc[5],1)):
                    self.qc.append(z_ideal, [6+7*pos])

    def readout(self, pos: int, shots: int, p = 0):      #measures the logical qubit on the one statevector (1 shot = this trajectory)
        if shots != 1:          #more shots would mean re-simulating the whole trajectory, loop over Steane7q objects outside instead
            raise ValueError("The memory optimized Steane7q.readout only supports shots=1 (loop externally for more shots).")
        p_error = pauli_error([["X",p/2],["I",1-p],["Z",p/2]])
        p_error_2 = pauli_error([["XI",p/4],["IX",p/4],["II",1-p],["ZI",p/4],["IZ",p/4]])

        noise_model = NoiseModel()
        noise_model.add_all_qubit_quantum_error(p_error, ['x', "z", 'h', "s", "sdg", "id", "t", "tdg"])  # Apply to single-qubit gates
        noise_model.add_all_qubit_quantum_error(p_error_2, ['cx'])  # Apply to 2-qubit gates

        #steane_ftec_leon.py simulated the whole last segment (everything since the last reset_qec()) with this noise model.
        #Here those gates already got self.noise_model, which is the same for every gate that can be in that segment
        #(no ry/rx/ccx, p = noise, bias = 0). Warn if that is ever not the case.
        if not self.qc.segment_noise_matches(noise_model):
            warnings.warn("readout(): the noise model of readout() differs from self.noise_model on gates of the last "
                          "segment, steane_ftec_leon.py would have used the readout noise on them.", RuntimeWarning)
        self.qc.set_noise_model(noise_model)

        read = ClassicalRegister(7)
        self.qc.add_register(read)

        for i in range(7):
            self.qc.id(i+7*pos)
            self.qc.measure(i+7*pos,read[6-i])

        bitstring = [self.qc.bitstring()]           #the one key of the 1-shot counts, spaces removed
        hmm = [1]                                   #its count

        allcbits = len(bitstring[0])                
        pre, preselected = [i[allcbits-3:allcbits-1] for i in bitstring], 0                 #Flags during intialization
        bits = [i[:7] for i in bitstring]                                                   #Bits that make up the logical qubits
        postprocess = [i[7:-9] for i in bitstring]                                 #Flags during qec to make it fault tolerant, if at least one strikes, need to discard shot

        # print(bitstring)
        # print(bits)
        # print("FLAGS: ", postprocess)

        for i in range(len(pre)):
            if pre[i].count("1") != 0:
                bits[i] = "pre"
                # print("AHAAAA wieso flag???")

        for i in range(len(bits)):                      #classical decoding, corrects a single bit flip instead of discarding
            if bits[i] != "pre":
                bits[i] = decode_7q(bits[i])

        if not self.postselection:                  #wenn postselect aus, dann soll er alle shots, die durch preselection raus sind, coinflip machen
            for i in range(len(bits)):
                if bits[i] == "pre":
                    if np.random.rand() < 0.5:
                        bits[i] = 0
                    else:
                        bits[i] = 1

        for i in range(len(postprocess)):                           #Postprocess von Flags bei QEC!
            if postprocess[i].count("1") != 0:
                if bits[i] != "pre" and bits[i] != "post":
                    bits[i] = "post"

        #print(bits)
        ones = 0
        zeros = 0
        post = 0
        #magic = 0

        for i in range(len(bits)):
            if bits[i] == 0:
                zeros += hmm[i]
            if bits[i] == 1:
                ones += hmm[i]
            if bits[i] == "post":
                post += hmm[i]
            if bits[i] == "pre":
                preselected += hmm[i]

        if shots == 1 and self.preselection_flag:                  #only valid for shots = 1 and we use the 1-FTEC-protocol!!!
            ones, zeros, post = 0, 0, 0
            preselected = 1
        
        ones = (ones/shots)
        zeros = (zeros/shots)
        post = (post/shots)
        preselected = (preselected/shots)

        self.ones = ones
        self.zeros = zeros
        self.post = post
        self.preselected = preselected

