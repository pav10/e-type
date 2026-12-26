from math import isqrt
def mult(x,y,n):return [sum(x[i]*y[j-i] for i in range(j+1)) for j in range(n)]
def prod(factors,n):
 z=[1]+[0]*(n-1)
 for x,e in factors:
    for j in range(e):z=mult(z,x,n)
 return z
def go(n=32):
 v=[int(isqrt(i)**2==i)*(2 if i else 1) for i in range(n)]
 w=[x*(-1)**i for i,x in enumerate(v)]
 e=[w[i//2] if i%2==0 else 0 for i in range(n)]
 t=[int(i%2==0 and isqrt(4*i+1)**2==4*i+1) for i in range(n)]
 p=[0]+prod([(w,4),(t,4)],n)[:-1]
 A=[];B=[]
 for j in range(13):
    A.append(prod([(v,96-8*j),(p,j)],n))
    B.append(([0]*(24-2*j)+prod([(t,96-8*j),(e,8*j)],n))[:n])
 c=[1]
 for j in range(1,10):c.append(-sum(A[i][j]*c[i] for i in range(j)))
 print(c)
 print('B6',-c[9],96-9*12)
 for b2,b4 in [(0,0),(2,0),(0,2)]:
    b=[(-1)**i*x*2**(96-12*i) for i,x in enumerate(c)] +[b4-b2*B[11][4],b2,0]
    print('shadow',b2,b4,[sum(x*B[i][j] for i,x in enumerate(b)) for j in range(0,23,2)])
    a=c+[(-1)**i*2**(12*i-96)*b[i] for i in range(10,13)]
    print('theta',a[10:],[sum(x*A[i][j] for i,x in enumerate(a)) for j in range(10,16)])
if __name__=='__main__':go()
