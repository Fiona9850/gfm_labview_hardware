"""Read a LabVIEW 2015 .vi block diagram without LabVIEW and print every indicator, feedback node and AO as an equation of its wires.
First: pip install pylabview, then python -m pylabview.readRSRC -x -i my.vi (makes my_BDHb.xml and my_FPHb.xml).
Then:  python vi_to_equations.py my"""
import sys,xml.etree.ElementTree as ET,re,collections
def load(p):
    t=open(p,encoding='utf-8',errors='replace').read()
    t=re.sub(r'&#x0*[0-8bcef];','',t,flags=re.I); t=re.sub(r'[\x00-\x08\x0b\x0c\x0e-\x1f]','',t)
    return ET.fromstring(t)
import struct
def build(prefix):
    r=load(prefix+'_BDHb.xml'); f=load(prefix+'_FPHb.xml')
    par={c:p for p in r.iter() for c in p}
    # FP labels
    lab={}
    for e in f.iter():
        if e.get('class')=='fPDCO':
            t=[x.findtext('textRec/text') for x in e.iter() if x.get('class') in('label','multiLabel') and x.findtext('partID')=='16' and x.find('textRec/text') is not None]
            lab[e.get('uid')]=(t[0].strip('"') if t else '?')
    D=[e for e in r.iter() if e.get('class')=='timeLoop'][0].find('diagramList')[0]
    T={} # term uid-> (node desc, role)
    N={}
    P={'105':'MUL','104':'SUB','103':'ADD','106':'DIV','118':'COERCE','39':'NEG','40':'SQRT','108':'QR','88':'SINCOS'}
    def add(node,desc,terms):
        for i,t in enumerate(terms):
            T[t.get('uid')]=(desc,i,t)
    def b(e):
        x=e.findtext('bounds'); return tuple(int(v) for v in re.findall(r'-?\d+',x)) if x else None
    for e in D.find('zPlaneList'):
        c=e.get('class'); tl=e.find('termList')
        if tl is None: continue
        d=P.get(e.findtext('primIndex'),'prim'+str(e.findtext('primIndex'))) if c=='prim' else c
        add(e,(d,e.get('uid'),b(e)),list(tl))
    for e in D.find('nodeList'):
        if e.get('class')=='sRN':
            for t in e.find('termList'):
                if t.get('class')=='fPTerm':
                    u=t.find('dco').get('uid'); T[t.get('uid')]=(('FP:'+lab.get(u,'?'),u,b(t)),0,t)
                else:
                    d=t.find('dco'); cv=None
                    if d is not None and d.get('class')=='bDConstDCO':
                        cvs=[x.text for x in d.iter('ConstValue')]
                        cv=cvs[0] if cvs else None
                        bb=[b(x) for x in d.iter('ddo')]
                        T[t.get('uid')]=(('CONST:'+str(cv),d.get('uid'),bb[0] if bb else None),0,t)
                    else: T[t.get('uid')]=(('sRN:'+str(d.get('class') if d is not None else None),t.get('uid'),b(t)),0,t)
    S=[(s.get('uid'),[t.get('uid') for t in s.find('termList')],s) for s in D.find('signalList')]
    return r,f,lab,D,T,S,par
def model(prefix):
    r,f,lab,D,T,S,par=build(prefix)
    AI=[bytes.fromhex(re.sub(r"[^0-9A-F]","",next(x.text for x in e.iter("id")))).decode("latin1") for i,e in sorted((T[u][1],T[u][2]) for u in T if T[u][0][0]=="xNode" and T[u][0][1]=="4680") if i<10]
    AI=[re.sub(r"^(\w+) \(([ABC]/AI\d).*$",r"\1[\2]",a) for a in AI]
    node={}
    for u,(d,i,e) in T.items(): node.setdefault(d[1],{})[i]=u
    net={}
    for su,ts,s in S:
        for t in ts: net[t]=(su,ts)
    def isout(t):
        d,i,e=T[t]; n=d[0]
        if n.startswith('CONST'): return True
        if n in('MUL','SUB','ADD','DIV','NEG','SQRT'): return i==0
        if n=='SINCOS': return i in(1,2)
        if n=='QR': return e.find('dco').findtext('termBounds')
        if n=='xNode': return i<10
        return None
    return r,f,lab,D,T,S,par,node,net,AI
import struct
M=model(sys.argv[1])
r,f,lab,D,T,S,par,node,net,AI=M
fl=lambda t:int(T[t][2].findtext('objFlags') or 0)
def issrc(t):
    n,i=T[t][0][0],T[t][1]
    if n.startswith('CONST'): return True
    if n.startswith('gRef') : return True
    if n.startswith('FP:PI_ON'): return True
    if n in('MUL','SUB','ADD','DIV','NEG','SQRT'): return i==0
    if n in('SINCOS',): return i in(1,2)
    if n in('QR','COERCE'): return i in(0,1)
    if n=='hiddenFBNode': return i==0
    if n=='slaveFBInputNode': return False
    if n=='mux': return i==0
    if n=='demux': return i>0
    if n=='xNode': return T[t][0][1]=='4680' and i<10
    if n=='xDataNode': return bool(fl(t)&0x1000) or T[t][0][1]=='1046'
    return bool(fl(t)&0x1000)
src={}; multi=[]
for su,ts,s in S:
    a=[t for t in ts if issrc(t)]
    if len(a)!=1: multi.append((su,[(T[t][0][0],T[t][0][1],T[t][1],hex(fl(t))) for t in ts]))
    for t in ts:
        if a and t!=a[0]: src[t]=a[0]
fbpair={}
for e in D.find('zPlaneList'):
    if e.get('class')=='hiddenFBNode': fbpair[e.get('uid')]=e.find('SlaveFBInputNode').get('uid')
def cval(n):
    h=n.split(':')[1]
    try: return struct.unpack('>d',bytes.fromhex(h[:16]))[0]
    except Exception: return h
names={}
def ex(t,dep=0,stop=()):
    """expr of input terminal t"""
    s=src.get(t)
    if s is None: return '<<UNWIRED>>'
    return out(s,dep,stop)
def out(s,dep=0,stop=()):
    d,i,e=T[s]; n,u=d[0],d[1]
    if n.startswith('CONST'):
        v=cval(n); return ('%.7g'%v if isinstance(v,float) else v)
    if n=='xNode': return AI[i]
    if n.startswith('FP:') or n.startswith('gRef'): return n
    if n=='hiddenFBNode': return f'FB{u}'
    k=node[u]; g=lambda j: ex(k[j],dep+1,stop)
    # stop at nets with an indicator
    if dep>0:
        for t in net[s][1]:
            if T[t][0][0].startswith('FP:') and 'chart' not in T[t][0][0] and 'input' not in T[t][0][0].lower(): return '{'+T[t][0][0][3:].strip()+'}'
    if n=='MUL': return f'({g(2)}*{g(1)})'
    if n=='ADD': return f'({g(2)} + {g(1)})'
    if n=='SUB': return f'({g(2)} - {g(1)})'
    if n=='DIV': return f'({g(2)} / {g(1)})'
    if n=='NEG': return f'-({g(1)})'
    if n=='SQRT': return f'sqrt({g(1)})'
    if n=='SINCOS': return ('sin' if i==1 else 'cos')+f'({g(0)})'
    if n=='QR': return ('rem' if i==1 else 'floorquot')+f'({g(3)},{g(2)})'
    if n=='COERCE': return ('clip' if i==1 else 'inrange')+f'({g(3)}, lo={g(2)}, up={g(4)})'
    if n=='mux': return 'bundle['+', '.join(ex(k[j],dep+1,stop) for j in sorted(k) if j>1)+']'
    if n=='demux': return f'unb{i}({ex(k[0],dep+1,stop)})'
    if n=='xDataNode': return f'xData{u}.{i}'
    return f'{n}#{u}.{i}'
if __name__=='__main__':
    print('nets without single source:',multi)
    print('\n-- indicators')
    for u in sorted(T,key=lambda u:(T[u][0][2] or (0,0))[1]):
        if T[u][0][0].startswith('FP:') and u in src: print(T[u][0][0][3:].strip().replace('\n',' '),'=',out(src[u],0))
    print('\n-- feedback')
    for h,s in fbpair.items(): print('FB'+h,'<=',ex(node[s][0]),' init',(ex(node[h][1]) if 1 in node[h] else "none"),' enable',(ex(node[s][1]) if 1 in node[s] else "none") )
    print('\n-- AO'); 
    for i in range(3): print(i,ex(node['16590'][i]))
