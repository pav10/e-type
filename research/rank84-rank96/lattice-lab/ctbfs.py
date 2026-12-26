from cttriple import *
from subprocess import run
def data(i):
    a=read(IN/f'CTorder-{i}.json')
    ids=sorted(random.Random(122+i).sample(range(len(a['mats'])),4))
    gs=[(V6[a['mats'][j]].T@I2).tolist() for j in ids]
    return str(len(gs))+'\n'+'\n'.join(' '.join(map(str,g)) for g in gs)+'\n'
if __name__=='__main__':
    for i in (0,12):
        with (LOG/f'ctbfs-{i}.log').open('w') as f:run(['./ctconjugates'],input=data(i),text=True,stdout=f,check=True)
        say('done',i)
