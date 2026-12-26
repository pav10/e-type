from quaternion_theta import *

def main():
    data={}
    for rank,a in [(40,18),(44,18),(44,22)]:
        records=[]
        for aa,s in limits(rank):
            if aa!=a or not 28<=s<=40:
                continue
            vals=list(possibilities(rank,a,s))
            if vals:records.append([a,s,vals])
        data[f'{rank}:{a}']=records
        print(rank,a,[(a,s,len(v))for a,s,v in records],flush=True)
    import json
    Path(__file__).with_name('positive-theta.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':
    main()
