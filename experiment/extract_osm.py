import osmium,json,sys,numpy as np
pbf=sys.argv[1]; bb=json.load(open(sys.argv[2])); out=sys.argv[3]
def src_type(t):
    lu=t.get('landuse'); 
    if t.get('man_made')=='works': return 'works'
    if t.get('power') in ('plant','substation','generator') and (t.get('power')!='generator' or t.get('generator:source') in ('gas','coal','oil','diesel')): return 'power'
    if lu=='landfill' or t.get('amenity')=='waste_disposal' and False: return 'landfill'
    if lu=='port' or t.get('industrial')=='port' or t.get('harbour')=='yes' or lu=='harbour': return 'port'
    if lu=='railway' or t.get('railway') in ('yard',) : return 'railway'
    if lu=='quarry': return 'quarry'
    if t.get('amenity')=='fuel': return 'fuel'
    if lu=='industrial': return 'industrial'
    return None
MAJ={'motorway','trunk','primary','secondary','tertiary','motorway_link','trunk_link','primary_link'}
R={c:{'src':[],'bld':[],'road':[],'city':[]} for c in bb}
def cities(lon,lat):
    return [c for c,b in bb.items() if b[0]<=lon<=b[2] and b[1]<=lat<=b[3]]
def area(pts):
    p=np.array(pts); 
    if len(p)<4: return 0.
    lat0=np.radians(p[:,1].mean()); x=p[:,0]*111320*np.cos(lat0); y=p[:,1]*110540
    return float(abs(np.dot(x,np.roll(y,1))-np.dot(y,np.roll(x,1)))/2)
class H(osmium.SimpleHandler):
    def node(self,n):
        t=n.tags
        if not len(t): return
        lon,lat=n.location.lon,n.location.lat
        cs=cities(lon,lat)
        if not cs: return
        st=src_type(t)
        for c in cs:
            if st: R[c]['src'].append([st,lon,lat,0.0])
            if t.get('place') in ('city','town') : R[c]['city'].append([t.get('name'),lon,lat,t.get('place')])
    def way(self,w):
        t=w.tags
        b='building' in t; hw=t.get('highway') in MAJ; st=src_type(t)
        if not(b or hw or st): return
        try: pts=[(n.lon,n.lat) for n in w.nodes]
        except osmium.InvalidLocationError: return
        if not pts: return
        lon=sum(p[0] for p in pts)/len(pts); lat=sum(p[1] for p in pts)/len(pts)
        cs=cities(lon,lat)
        if not cs: return
        for c in cs:
            if st: R[c]['src'].append([st,lon,lat,area(pts)])
            if b: R[c]['bld'].append([round(lon,6),round(lat,6),round(area(pts),1)])
            if hw: R[c]['road'].append([t.get('highway'),pts])
h=H(); h.apply_file(pbf,locations=True,idx='flex_mem')
for c in R: print(c,{k:len(v) for k,v in R[c].items()}, R[c]['city'][:5])
json.dump(R,open(out,'w'))
