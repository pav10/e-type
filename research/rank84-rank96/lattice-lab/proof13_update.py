from chain13 import *
def improve(key,obj,pairs,block=34):
    path=PR/'stab13'/(key+'-chains.json')
    if not path.exists():return
    rows=read(path)
    H,U=map(mat,(obj['G'],obj['U']))
    for row in rows:
        b,v,w,c=row
        if w:continue
        B=member(U,*b);V=member(U,*v)
        x=witness([B,V,U,ort(V,H),ort(B,H),e(8)],2,H,method=block)
        if x:row[2]=x;row[3]=[]
        say(key,b,v,len(x),len(c))
    mkout(path,rows)
if __name__=='__main__':
    for key,obj,pairs in choices():
        dest=PR/'stab13'/(key+'-chains.json')
        if not dest.exists():test(obj,pairs,key)
        improve(key,obj,pairs)
