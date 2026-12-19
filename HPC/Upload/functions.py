import pyfiles.steane_ftec_leon as s
import pyfiles.steane_memoryoptimized as s_opt
# import pyfiles.rotsurf_ftec as rsf
# import pyfiles.bigsteane as bst
# import pyfiles.bigsteane_ftec as bstf
import pyfiles.classes as c
import pyfiles.classes_memoryoptimized as c_opt
import numpy as np

def gen_data(name):                           #code OG
    p = [1e-5]
    # p = [10**(-i-1) for i in range(7)][1:]
    # p = np.linspace(0.0001,0.001,5)
    # p= np.linspace(0.0005,0.0015,11)
    y, y_qec = [],[]
    err, err_qec = [], []

############################################################################################################################
    for r in p:  
        y_list = c_opt.avg7_RZ_ramsey_htoff(5, 3, r, qec = True, k = 1, bias = -1e2, short=True)        
        y.append(np.mean(y_list)), err.append(np.std(y_list))
        # y1_list = c.avg7_RZ_ramsey_htoff(3, 3, r, qec = True, k = 1, bias = -1e99, short=True)      
        # y_qec.append(np.mean(y1_list)), err_qec.append(np.std(y1_list))

    # data = np.array((p, y, y_qec, err, err_qec))
    data = np.array((p, y, err))
    np.savetxt("opt_d5_rz_short_newshorqec_crossover_1e2_angle0_2{}.txt".format(name), data, delimiter=",")
############################################################################################################################
    # for r in p:  
    #         y_list = s_opt.avg7_ramsey(3, r, qec = True, k = 1, bias = 0, denseqec=False)  
    #         y.append(np.mean(y_list)), err.append(np.std(y_list))
    #         # y1_list = s.avg7_ramsey("steane", 3, r, qec = True, k = 1, bias = 0, post = True)
    #         # y_qec.append(np.mean(y1_list)), err_qec.append(np.std(y1_list))
    
    # data = np.array((p, y, err))
    # # data = np.array((p, y, err))
    # np.savetxt("opt_steane_master_cross_2k{}.txt".format(name), data, delimiter=",")
    
