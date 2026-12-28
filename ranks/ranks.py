"""Usage: python ranks.py [--certify] [--workers 2] 2 3 4 ...
PARI 2.15.4 via cypari 2.5.7. Run in a writable directory."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,json

def check(job):
    from cypari import pari
    a,certify=job
    pari.allocatemem(64000000,256000000,silent=True)
    pari('setrand(1)')
    pari(f'E=ellinit([0,0,1,-{a}^2,0]);R=ellrankinit(E)')
    assert int(pari('#R[3]'))==1
    certified=False
    if certify:
        if int(pari('bnfcertify(R[3][1])'))!=1:
            raise ValueError('uncertified number field')
        certified=True
    r=pari(f'ellrank(R,0,[[0,0],[{a},0]])')
    data=dict(a=a,version=str(pari('version()')),polynomial=str(pari('R[3][1].pol')),
              certified_field=certified,lower=int(r[0]),upper=int(r[1]),s=int(r[2]),
              points=[[str(x),str(y)] for x,y in r[3]])
    target=Path('certs' if certify else 'results')
    target.mkdir(exist_ok=True)
    (target/f'{a}.json').write_text(json.dumps(data)+'\n')
    print(a,r[0],r[1],certified,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('a',type=int,nargs='*')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--certify',action='store_true')
    args=p.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(check,[(a,args.certify) for a in args.a or range(2,401)]))
