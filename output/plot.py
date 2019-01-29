import numpy as np
import matplotlib.pyplot as plt
import mpltex


Data = np.loadtxt('OUTPUT_Om0.5_Beta0.txt')
# 0:x, 1:Hdc, 2:Error, 3:p 

Data = Data[np.argsort(Data[:, 0])]

@mpltex.acs_decorator

def my_plot():

    fig, ax = plt.subplots(1)
    linestyles = mpltex.linestyle_generator(markers=[])

    ax.semilogy(Data[:,0], Data[:,1]/4./3.14, label= r'$\omega_0= 0.5, \beta=0.$', **linestyles.next())

    ax.set_xlim([0.,1.])
    ax.set_ylim([0.1,10])

    ax.set_xlabel(r'$w_2$')
    ax.set_ylabel(r'$w(1-w)H(w)$')

    ax.legend(loc='best', ncol=1, fontsize=6)

    fig.tight_layout(pad=0.5)

    plt.show()

my_plot()






