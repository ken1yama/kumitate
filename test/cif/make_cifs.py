import json, numpy as np
import os
HERE=os.path.dirname(os.path.abspath(__file__))
d=json.load(open(os.path.join(HERE,'..','..','gen','data.json')))
F={f['key']:f for f in d['fragments']}
def cellM(a,b,c,al,be,ga):
    r=np.pi/180; ca,cb,cg,sg=np.cos(al*r),np.cos(be*r),np.cos(ga*r),np.sin(ga*r)
    cy=(ca-cb*cg)/sg; cz=np.sqrt(1-cb*cb-cy*cy)
    return np.array([[a,b*cg,c*cb],[0,b*sg,c*cy],[0,0,c*cz]])
def fmt(x): return f"{x:.5f}({np.random.randint(1,9)})"
def write(name,cell,ops,atoms):
    M=cellM(*cell); Mi=np.linalg.inv(M)
    L=[f"data_{name}","_chemical_formula_sum 'test'",f"_cell_length_a {cell[0]:.4f}(3)",f"_cell_length_b {cell[1]:.4f}(3)",f"_cell_length_c {cell[2]:.4f}(4)",
       f"_cell_angle_alpha {cell[3]:.3f}(2)",f"_cell_angle_beta {cell[4]:.3f}(2)",f"_cell_angle_gamma {cell[5]:.3f}(2)","loop_"," _space_group_symop_operation_xyz"]
    L+= [f" '{o}'" for o in ops]
    L+=["","loop_"," _atom_site_label"," _atom_site_type_symbol"," _atom_site_fract_x"," _atom_site_fract_y"," _atom_site_fract_z"," _atom_site_U_iso_or_equiv"," _atom_site_adp_type"," _atom_site_occupancy"," _atom_site_calc_flag"," _atom_site_disorder_assembly"," _atom_site_disorder_group"]
    cnt={}
    for el,cart,occ,part,asm in atoms:
        f=Mi@np.array(cart); cnt[el]=cnt.get(el,0)+1
        lab=f"{el}{cnt[el]}"+("A" if part==1 else "B" if part==2 else "")
        L.append(f"{lab} {el} {fmt(f[0])} {fmt(f[1])} {fmt(f[2])} 0.0300(5) Uani {occ:.3f}" if occ!=1 else f"{lab} {el} {fmt(f[0])} {fmt(f[1])} {fmt(f[2])} 0.0300(5) Uani 1")
        L[-1]+=(" calc" if el=='H' else " d")+(f" {asm or chr(46)} {part}" if part else " . .")
    open(os.path.join(HERE,name+'.cif'),'w').write("\n".join(L)+"\n")
np.random.seed(1)
# ---------- A: ZnP on inversion centre (P-1), disordered OMe on a meso carbon, plus water ----------
cell=(10.12,11.34,8.73,95.1,103.4,88.2); M=cellM(*cell)
Z=F['porphine']; at=[(a[0],np.array(a[1:])) for a in Z['atoms'] if not (a[0]=='H' and abs(a[3])>1)]
# rotate the molecule a bit (not aligned with cell) and put Zn at (1/2,1/2,1/2)
th=0.4; R=np.array([[np.cos(th),0,np.sin(th)],[0,1,0],[-np.sin(th),0,np.cos(th)]])
cen=M@np.array([0.5,0.5,0.5]); at=[(e,R@p+cen) for e,p in at]
n=np.array([0.3,1,0.1]); half=[(e,p) for e,p in at if e!='Zn' and np.dot(p-cen,n)>0]
zn=[(e,p) for e,p in at if e=='Zn']
# meso H in this half: H whose distance from centre ~3.3-3.5 (meso H at ~4.49? choose H nearest to a direction between two N)
Hs=[(i,p) for i,(e,p) in enumerate(half) if e=='H']
dists=[np.linalg.norm(p-cen) for i,p in Hs]
# meso H are the ones at ~4.49 from centre? beta-H at ~5.2; take the closest H
mi=Hs[int(np.argmin(dists))][0]; mesoH=half[mi][1]
cm=[p for e,p in half if e=='C' and abs(np.linalg.norm(p-mesoH)-1.09)<0.05][0]
u=(mesoH-cm)/np.linalg.norm(mesoH-cm); O=cm+u*1.36
v=np.cross(u,R@np.array([0,0,1])); v/=np.linalg.norm(v)
def methyl(side):
    cdir=np.cos(np.radians(70))*u+np.sin(np.radians(70))*v*side
    Cm=O+cdir*1.42; w=np.cross(cdir,u); w/=np.linalg.norm(w)
    Hs=[]
    for k in range(3):
        ang=2*np.pi*k/3; perp=np.cos(ang)*np.cross(w,cdir)+np.sin(ang)*w
        Hs.append(Cm+cdir*0.36+perp*1.03)
    return Cm,Hs
asym=[(e,p,1.0,0,'') for e,p in zn]+[(e,p,1.0,0,'') for i,(e,p) in enumerate(half) if i!=mi]+[('O',O,1.0,0,'')]
for part,occ,side in ((1,0.62,1),(2,0.38,-1)):
    Cm,Hs=methyl(side); asym.append(('C',Cm,occ,part,'A')); asym+= [('H',h,occ,part,'A') for h in Hs]
# water in a general position away from the porphyrin
Ow=M@np.array([0.08,0.12,0.9]); asym+=[('O',Ow,1.0,0,''),('H',Ow+np.array([0.96,0,0]),1.0,0,''),('H',Ow+np.array([-0.24,0.93,0]),1.0,0,'')]
write('A_ZnP_OMe_disorder',cell,['x, y, z','-x, -y, -z'],asym)
# ---------- B: toluene disordered over an inversion centre (PART -1) ----------
cellB=(7.1,8.2,9.3,90,101.2,90)
MB=cellM(*cellB); tol=[('C',np.array([0,0,0]))]
ring=[np.array([1.395*np.cos(k*np.pi/3),1.395*np.sin(k*np.pi/3),0]) for k in range(6)]
c0=MB@np.array([0.5,0,0.5])
atoms=[('C',r) for r in ring]+[('H',ring[k]*(2.48/1.395)) for k in range(1,6)]+[('C',ring[0]*(2.9/1.395))]
cme=ring[0]*(2.9/1.395); atoms+=[('H',cme+np.array([0.36,1.03*np.cos(a),1.03*np.sin(a)])) for a in (0,2.094,4.189)]
RotB=np.array([[0.8,0.6,0],[-0.6,0.8,0],[0,0,1]])@np.array([[1,0,0],[0,np.cos(0.5),-np.sin(0.5)],[0,np.sin(0.5),np.cos(0.5)]])
asymB=[(e,RotB@p+c0,0.5,-1,'') for e,p in atoms]
write('B_toluene_Pm1',cellB,['x, y, z','-x+1, -y, -z+1'],asymB)
# ---------- C: naphthalene half molecule on an inversion centre, P2(1)/c ----------
cellC=(8.23,6.00,8.66,90,122.9,90); MC=cellM(*cellC)
N=F['naphthalene']; at=[(a[0],np.array(a[1:])) for a in N['atoms']]
cc=np.mean([p for e,p in at],0); at=[(e,p-cc) for e,p in at]
c0=MC@np.array([0.5,0.5,0.0]); RotC=np.array([[np.cos(1.1),-np.sin(1.1),0],[np.sin(1.1),np.cos(1.1),0],[0,0,1]])@np.array([[1,0,0],[0,np.cos(0.7),-np.sin(0.7)],[0,np.sin(0.7),np.cos(0.7)]])
nn=np.array([1,0.2,0.05]); halfC=[(e,p) for e,p in at if np.dot(p,nn)>0]
write('C_naphthalene_P21c',cellC,['x, y, z','-x, y+1/2, -z+1/2','-x, -y, -z','x, -y-1/2, z-1/2'],[(e,RotC@p+c0,1.0,0,'') for e,p in halfC])
print('half ZnP atoms',len(half)+1,'naph half',len(halfC))
