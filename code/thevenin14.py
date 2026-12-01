"""Thevenin reactance and reactive load at the weakest load bus (bus 14) of the IEEE 14-bus test system (MATPOWER/PYPOWER case14 data).
Generator buses are treated as ideal voltage sources; line resistances are kept in Z but only the reactance is used downstream."""
import numpy as np
from pypower.case14 import case14
from pypower.makeYbus import makeYbus
from pypower.ext2int import ext2int
c=ext2int(case14());bus,gen,br=c['bus'],c['gen'],c['branch']
Y=makeYbus(c['baseMVA'],bus,br)[0].toarray()
gb=set(gen[:,0].astype(int));load=[i for i in range(len(bus)) if i not in gb]
Z=np.linalg.inv(Y[np.ix_(load,load)]);j=max(range(len(load)),key=lambda t:Z[t,t].imag)
ext=int(c['order']['bus']['i2e'][load[j]])
res=dict(ext_bus=ext,R=Z[j,j].real,X=Z[j,j].imag,Qd=bus[load[j],3]/c['baseMVA'],Pd=bus[load[j],2]/c['baseMVA'])
print(res);open('../results/ieee14_thevenin.txt','w').write(str(res)+'\n')
