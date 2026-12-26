from real17fold import *
root17=PR/'real17'
def refine(i,j,fold,U):
    f=root17/f'neg-{i}-{j}.json'
    if f.exists():return
    rows=[]
    for k,(B,_,_) in enumerate(sublist()):
        W=U*mat(B.tolist()) if B.shape[1] else p.matrix(6,0)
        rows.append(test(fold,U,W,4))
    say(i,j,len(rows),Counter(w[0] if w else 'open' for w in rows))
    mkout(f,rows)
def open4(i):
    pos=read(root17/f'four-{i}.json');A=read(IN/f'real17flags-{i}.json')[0]
    return [(j,mat(a)) for j,a in enumerate(A) if not pos[j]]
def refine2(i,j,fold,U):
    dest=root17/f'two-{i}-{j}.json'
    if dest.exists():return
    src=root17/f'neg-{i}-{j}.json'
    if not src.exists():return
    neg=read(src)
    out=[]
    for k,row in enumerate(neg):
        if row:continue
        B=sublist()[k][0]
        W=U*mat(B.tolist()) if B.shape[1] else p.matrix(6,0)
        for b in (20,30,40):
            x=test(fold,U,W,2,b)
            if x:break
        if not x:say('OPEN',i,j,k)
        out.append([k,x])
    say('two',i,j,len(out),Counter(x[0] if x else 'open' for k,x in out))
    mkout(dest,out)
def alltests():
    for i in range(10):
        if not open4(i):continue
        neg=prep(i,4,-1);two=prep(i,2,1)
        for j,U in open4(i):
            refine(i,j,neg,U);refine2(i,j,two,U)
if __name__=='__main__':alltests()
