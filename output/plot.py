import numpy as np
import matplotlib.pyplot as plt
import mpltex
from matplotlib import cm

OMEGA1 = '0.05'
BETA1 = '0'

OMEGA2 = '0.1'
BETA2 = '0'

OMEGA3 = '0.15'
BETA3 = '0'

OMEGA4 = '0.25'
BETA4 = '0'

OMEGA5 = '0.5'
BETA5 = '0'

# 0:x, 1:Hdc, 2:Error, 3:p 
Data1 = np.loadtxt('OUTPUT_Om'+OMEGA1+'_Beta'+BETA1+'.txt')
Data2 = np.loadtxt('OUTPUT_Om'+OMEGA2+'_Beta'+BETA2+'.txt')
Data3 = np.loadtxt('OUTPUT_Om'+OMEGA3+'_Beta'+BETA3+'.txt')
Data4 = np.loadtxt('OUTPUT_Om'+OMEGA4+'_Beta'+BETA4+'.txt')
Data5 = np.loadtxt('OUTPUT_Om'+OMEGA5+'_Beta'+BETA5+'.txt')

Data1 = Data1[np.argsort(Data1[:, 0])]
Data2 = Data2[np.argsort(Data2[:, 0])]
Data3 = Data3[np.argsort(Data3[:, 0])]
Data4 = Data4[np.argsort(Data4[:, 0])]
Data5 = Data5[np.argsort(Data5[:, 0])]

@mpltex.acs_decorator

def my_plot2():

    fig, ax = plt.subplots(1)
    linestyles = mpltex.linestyle_generator(markers=[])

    ax.semilogy(Data1[:,0], (1-Data1[:,0])*Data1[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA1+r'$, \beta=$'+BETA1, linewidth = 1, color = cm.viridis(220))
    ax.fill_between(Data1[:,0], (1-Data1[:,0])*(Data1[:,1]-Data1[:,2]*10.)/4./3.14, (1-Data1[:,0])*(Data1[:,1]+Data1[:,2]*10.)/4./3.14, color = cm.viridis(220), alpha= 0.2)
    ax.bar(Data1[:,0], Data1[:,3], width = 0.005, color= cm.viridis(220), alpha= 0.4)
    
    ax.semilogy(Data2[:,0], (1-Data2[:,0])*Data2[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA2+r'$, \beta=$'+BETA2, linewidth = 1, color = cm.viridis(165), dashes=[6,3])
    ax.fill_between(Data2[:,0], (1-Data2[:,0])*(Data2[:,1]-Data2[:,2]*10.)/4./3.14, (1-Data2[:,0])*(Data2[:,1]+Data2[:,2]*10.)/4./3.14, color = cm.viridis(165), alpha= 0.2)
    ax.bar(Data2[:,0], Data2[:,3], width = 0.005, color=cm.viridis(165), alpha= 0.4)
    
    ax.semilogy(Data3[:,0], (1-Data3[:,0])*Data3[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA3+r'$, \beta=$'+BETA3, linewidth = 1, color = cm.viridis(110), dashes=[3,3])
    ax.fill_between(Data3[:,0], (1-Data3[:,0])*(Data3[:,1]-Data3[:,2]*10.)/4./3.14, (1-Data3[:,0])*(Data3[:,1]+Data3[:,2]*10.)/4./3.14, color = cm.viridis(110), alpha= 0.2)
    ax.bar(Data3[:,0], Data3[:,3], width = 0.005, color=cm.viridis(110), alpha= 0.4)
    
    ax.semilogy(Data4[:,0], (1-Data4[:,0])*Data4[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA4+r'$, \beta=$'+BETA4, linewidth = 1, color = cm.viridis(55), dashes=[3,2,1,2])
    ax.fill_between(Data4[:,0], (1-Data4[:,0])*(Data4[:,1]-Data4[:,2]*10.)/4./3.14, (1-Data4[:,0])*(Data4[:,1]+Data4[:,2]*10.)/4./3.14, color = cm.viridis(55), alpha= 0.2)
    ax.bar(Data4[:,0], Data4[:,3], width = 0.005, color=cm.viridis(55), alpha= 0.4)
    
    ax.semilogy(Data5[:,0], (1-Data5[:,0])*Data5[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA5+r'$, \beta=$'+BETA5, linewidth = 1, color = cm.viridis(0), dashes=[1,1])
    ax.fill_between(Data5[:,0], (1-Data5[:,0])*(Data5[:,1]-Data5[:,2]*10.)/4./3.14, (1-Data5[:,0])*(Data5[:,1]+Data5[:,2]*10.)/4./3.14, color = cm.viridis(0), alpha= 0.2)
    ax.bar(Data5[:,0], Data5[:,3], width = 0.005, color=cm.viridis(0), alpha= 0.4)

    ax.set_xlim([0.,1.])
    ax.set_ylim([0.1,10])

    ax.set_xlabel(r'$w_2$')
    ax.set_ylabel(r'$w(1-w)H(w)$')

    ax.legend(loc='best', ncol=1, fontsize=6)

    fig.tight_layout(pad=0.5)

    plt.show()

my_plot2()


#-------------------------------------------------------------------------------
@mpltex.acs_decorator

def my_plot():

    fig, ax = plt.subplots(1)
    linestyles = mpltex.linestyle_generator(markers=[])

    ax.semilogy(Data1[:,0], (1-Data1[:,0])*Data1[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA1+r'$, \beta=$'+BETA1, linewidth = 1, color = cm.viridis(220))
    
    ax.semilogy(Data2[:,0], (1-Data2[:,0])*Data2[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA2+r'$, \beta=$'+BETA2, linewidth = 1, color = cm.viridis(165), dashes=[6,3])
    
    ax.semilogy(Data3[:,0], (1-Data3[:,0])*Data3[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA3+r'$, \beta=$'+BETA3, linewidth = 1, color = cm.viridis(110), dashes=[3,3])
    
    ax.semilogy(Data4[:,0], (1-Data4[:,0])*Data4[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA4+r'$, \beta=$'+BETA4, linewidth = 1, color = cm.viridis(55), dashes=[3,2,1,2])
    
    ax.semilogy(Data5[:,0], (1-Data5[:,0])*Data5[:,1]/4./3.14, label= r'$\omega_0=$'+OMEGA5+r'$, \beta=$'+BETA5, linewidth = 1, color = cm.viridis(0), dashes=[1,1])

    ax.set_xlim([0.,1.])
    ax.set_ylim([0.1,10])

    ax.set_xlabel(r'$w_2$')
    ax.set_ylabel(r'$w(1-w)H(w)$')

    ax.legend(loc='best', ncol=1, fontsize=6)

    fig.tight_layout(pad=0.5)

    plt.show()

my_plot()






