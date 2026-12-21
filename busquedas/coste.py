# Elige celdas: coste de verificar d=lower+1 por Brouwer-Zimmermann y "debilidad" de la cota (lower - d típico aleatorio)
import csv, math, sys
def dtyp(q,n,k):
    cum=0
    for w in range(1,n+1):
        cum+=math.exp(math.lgamma(n+1)-math.lgamma(w+1)-math.lgamma(n-w+1)+w*math.log(q-1)-(n-k)*math.log(q)-math.log(q-1))
        if cum>=1: return w
def coste(q,n,k,D):
    s=n//k; r=n-s*k
    sets=[k]*s+([r] if r>0 else [])
    lev=[0]*len(sets)
    def lb(): return sum(max(0,lev[i]+1-(k-sets[i])) for i in range(len(sets)))
    tot=0
    while lb()<D:
        # subir el conjunto con mayor aporte por coste (los completos)
        i=min(range(len(sets)),key=lambda i:(lev[i] if sets[i]==k else 10**9 if lev[i]+1-(k-sets[i])<0 else lev[i]))
        lev[i]+=1; t=lev[i]
        tot+=math.comb(k,t)*(q-1)**(t-1)
    return tot
if __name__=='__main__':
    rows=[r for r in csv.DictReader(open('../investigacion/datos/tablas_parseadas.csv' if len(sys.argv)<2 else sys.argv[1])) if r['tipo']=='lineal' and r['q'] in ('8','9')]
    out=[]
    for r in rows:
        q,n,k,lo,up=int(r['q']),int(r['n']),int(r['k']),int(r['lower']),int(r['upper'])
        if not (40<=n<=90 and 12<=k<=40) or lo>=up: continue
        c=coste(q,n,k,lo+1)
        if c>2e13: continue
        out.append((lo-dtyp(q,n,k),q,n,k,lo,up,'%.1e'%c))
    out.sort()
    for o in out[:60]: print(o)
