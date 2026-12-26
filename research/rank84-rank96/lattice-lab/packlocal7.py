from verify_local7 import *
Z={'local':np.loadtxt(OUT/'local7b.txt',np.int32)}
for c,bad in read(OUT/'seven-missing.json'):
 k=''.join(map(str,c))
 P=OUT/(f'supp-{k}.txt' if int(k) else 'scalar0.log')
 w=np.loadtxt(P,np.int32,ndmin=2)
 z=np.column_stack([w[:,0],w[:,1::2]*7+w[:,2::2]])
 Z['c'+k]=z
np.savez_compressed(IN/'support7.npz',**Z)
