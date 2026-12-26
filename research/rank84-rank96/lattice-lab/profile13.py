from Q13bfs import *
def state(i):
 d=read(IN/'Q13all.json')[i];P=mat(d['P'])/d['den']
 G,R,_=initial()
 return gram(P,G),[P**-1*r*P for r in R],P,list(map(mat,d['aut']))
def run(i,l):
 G,R,P,g=state(i)
 for j,(x,w)in enumerate(orbits(R,g,l)):
  say('row',j,w)
  for k,(A,Z,D)in enumerate(nb3(G,R,x)):
   t=time.process_time()
   F,T=frame(A,Z,d=4)
   v=frame_indices(F,T)
   V,L,B,K=T
   n=(V@arr(A)*V).sum(axis=1)
   candidates=[np.flatnonzero((K==F[1][a,:,a]).all(axis=1))for a in range(4)]
   def count(a):
    h=candidates[a]
    out=[len(h)]
    for b in range(a):
        h=h[(V[h]@B[v[b]].T==F[1][b,:,a]).all(axis=1)]
        out.append(len(h))
    return out
   say(j,k,F[0],len(V),n[v].tolist(),[count(a)for a in range(4)],round(time.process_time()-t,2))
  if j>=9:break
if __name__=='__main__':run(5,0)
