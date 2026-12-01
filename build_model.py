import math, random, json
from pathlib import Path
from collections import defaultdict
import numpy as np
import trimesh as tm
P=Path(__file__).resolve().parent
# dimensions in model units, converted to metres (0.1m/unit). y = vertical.
COL={'Epidermis':'337f77','Dinding epidermis':'65a99b','Korteks':'a9d8af','Dinding korteks':'7cae96','Empulur':'dbefdf','Dinding empulur':'9fc3ad','Jaringan parenkim':'e8dfd3','Dinding parenkim':'c1aaa4','Zona berkas':'9fc5a3','Seludang berkas':'638b87','Floem':'c56b9d','Dinding floem':'974a7b','Kambium':'e1b34a','Xilem':'438eb6','Lumen xilem':'274e67'}

def build(kind):
 rng=random.Random(37 if kind=='dikotil' else 53); groups=defaultdict(list); anchors=[]
 def add(g,m):
  groups[g].append(m)
  # Reflect only exposed cross-section detail, not the cylinder core or side wall.
  if m.bounds[0,1] > .70:
   other=m.copy(); transform=np.eye(4);transform[1,1]=-1;transform[1,3]=.75
   other.apply_transform(transform);groups[g].append(other)
 def cyl(g,x,z,r,y,h,n=14):
  m=tm.creation.cylinder(radius=r,height=h,sections=n);m.apply_transform(tm.transformations.rotation_matrix(-math.pi/2,[1,0,0]));m.apply_translation([x,y,z]);add(g,m)
 def ring(g,x,z,ri,ro,y,h,n=24):
  m=tm.creation.annulus(r_min=ri,r_max=ro,height=h,sections=n);m.apply_transform(tm.transformations.rotation_matrix(-math.pi/2,[1,0,0]));m.apply_translation([x,y,z]);add(g,m)
 def cell(g,wall,x,z,r,y=.76,h=.033,n=6,ang=0):
  # bevelled cap, dark edge at base and lighter centre; flat cells sit on the exposed cut.
  angles=np.arange(n)*2*math.pi/n+ang
  verts=[]
  for rr,yy in [(r*.94,y-h/2),(r,y-h*.12),(r*.83,y+h/2)]:
   verts.extend([[x+rr*math.cos(a),yy,z+rr*math.sin(a)] for a in angles])
  faces=[]
  for k in range(2):
   for i in range(n):
    a=k*n+i;b=k*n+(i+1)%n;c=(k+1)*n+(i+1)%n;d=(k+1)*n+i;faces.extend([[a,c,b],[a,d,c]])
  add(wall,tm.Trimesh(vertices=verts,faces=faces,process=False))
  add(g,tm.Trimesh(vertices=verts[2*n:],faces=[[0,i+1,i] for i in range(1,n-1)],process=False))
 def anchor(name,x,z,side,y=.80): anchors.append([name,[round(x*.1,5),round(y*.1,5),round(z*.1,5)],side])
 # base geometry and top tissue field
 if kind=='dikotil':
  cyl('Empulur',0,0,.46,.375,.75,100)
  for ri,ro,g in [(.46,.79,'Zona berkas'),(.79,.963,'Korteks'),(.963,1,'Epidermis')]:ring(g,0,0,ri,ro,.375,.75,112)
 else:
  cyl('Jaringan parenkim',0,0,.963,.375,.75,112);ring('Epidermis',0,0,.963,1,.375,.75,112)
 bundles=[]
 if kind=='dikotil':
  for i in range(12):
   a=2*math.pi*i/12;bundles.append((.625*math.cos(a),.625*math.sin(a),a,.125,.158))
 else:
  # scattered bundles, more numerous and smaller towards the stem periphery.
  for count,rad,jit,br in [(19,.855,.035,.052),(14,.65,.06,.067),(8,.42,.065,.078),(4,.19,.045,.079)]:
   phase=rng.uniform(0,2*math.pi)
   for i in range(count):
    a=phase+2*math.pi*i/count+rng.uniform(-.06,.06);r=rad+rng.uniform(-jit,jit);bundles.append((r*math.cos(a),r*math.sin(a),a,br,br*1.18))
  bundles.append((.025,-.015,1.3,.074,.089))
 def inbundle(x,z,pad=.022):
  for bx,bz,a,t,r in bundles:
   dx=x-bx;dz=z-bz;u=dx*math.cos(a)+dz*math.sin(a);v=-dx*math.sin(a)+dz*math.cos(a)
   if (u/(r+pad))**2+(v/(t+pad))**2<1:return True
  return False
 # hex-like cellular mosaic, including interfascicular ground tissue.
 step=.064 if kind=='dikotil' else .058
 for j in range(-20,21):
  for i in range(-20,21):
   x=(i+.5*(j%2))*step+rng.uniform(-.006,.006);z=j*step*.866+rng.uniform(-.006,.006);r=math.hypot(x,z)
   if r>.934 or inbundle(x,z):continue
   if kind=='dikotil':
    g='Empulur' if r<.455 else 'Korteks';wall='Dinding empulur' if g=='Empulur' else 'Dinding korteks'
   else:g='Jaringan parenkim';wall='Dinding parenkim'
   cell(g,wall,x,z,step*rng.uniform(.48,.53),ang=rng.uniform(0,.5))
 for k in range(96):
  a=k*2*math.pi/96;x=.98*math.cos(a);z=.98*math.sin(a)
  cell('Epidermis','Dinding epidermis',x,z,.022,y=.765,h=.043,n=7,ang=a)
  cyl('Dinding epidermis',x*1.015,z*1.015,.0036,.38,.73,6)
 # vascular bundles: radial orientation, xylem inwards, phloem outwards
 for bx,bz,a,t,r in bundles:
  u=np.array([math.cos(a),math.sin(a)]);v=np.array([-math.sin(a),math.cos(a)]);c=np.array([bx,bz])
  def pos(rad,tan):return c+rad*u+tan*v
  if kind=='monokotil':
   # elliptical bundle sheath beneath the vascular components
   m=tm.creation.cylinder(radius=1,height=.024,sections=26);m.apply_transform(tm.transformations.rotation_matrix(-math.pi/2,[1,0,0]));m.apply_scale([r,.5,t]);m.apply_transform(tm.transformations.rotation_matrix(-a,[0,1,0]));m.apply_translation([bx,.761,bz]);add('Seludang berkas',m)
   for off in [-.39,.39]:
    x,z=pos(-r*.24,t*off);rr=t*.25
    ring('Xilem',x,z,rr*.54,rr,.788,.038,14);cyl('Lumen xilem',x,z,rr*.55,.776,.004,14)
   x,z=pos(-r*.65,0);rr=t*.15;ring('Xilem',x,z,rr*.48,rr,.783,.028,12);cyl('Lumen xilem',x,z,rr*.5,.773,.003,12)
   for rad,num,span in [(r*.28,3,t*.48),(r*.57,2,t*.26)]:
    for tan in np.linspace(-span,span,num):
     x,z=pos(rad,tan);cell('Floem','Dinding floem',x,z,t*.20,y=.786,h=.036,n=7)
  else:
   for rad,num,span,rr in [(-.106,4,.067,.024),(-.054,5,.085,.026),(-.006,5,.092,.024)]:
    for tan in np.linspace(-span,span,num):
     x,z=pos(rad,tan);ring('Xilem',x,z,rr*.50,rr,.79,.045,14);cyl('Lumen xilem',x,z,rr*.52,.771,.005,14)
   for tan in np.linspace(-.100,.100,8):
    x,z=pos(.041,tan);cell('Kambium','Kambium',x,z,.014,y=.79,h=.04,n=6)
   for rad,num,span in [(.081,5,.096),(.124,4,.072)]:
    for tan in np.linspace(-span,span,num):
     x,z=pos(rad,tan);cell('Floem','Dinding floem',x,z,.022,y=.79,h=.042,n=7)
 if kind=='dikotil':
  anchor('Epidermis',-.86,-.46,'left');anchor('Parenkim korteks',-.87,-.13,'left');anchor('Parenkim empulur',-.23,.07,'left');anchor('Berkas pengangkut',-.625*math.cos(math.pi/6),.625*math.sin(math.pi/6),'left')
  anchor('Floem',.706*math.cos(-math.pi/6),.706*math.sin(-math.pi/6),'right');anchor('Kambium',.666,0,'right');anchor('Xilem',.571*math.cos(math.pi/6),.571*math.sin(math.pi/6),'right')
 else:
  anchor('Epidermis',-.89,-.41,'left');anchor('Jaringan parenkim',-.08,.30,'left');
  b=min(bundles,key=lambda b:(b[0]-.62)**2+(b[1]+.25)**2);bx,bz,a,t,r=b;anchor('Berkas pengangkut',bx,bz,'right')
  b=min(bundles,key=lambda b:(b[0]-.45)**2+(b[1]-.5)**2);bx,bz,a,t,r=b;anchor('Floem',bx+r*.28*math.cos(a),bz+r*.28*math.sin(a),'right');anchor('Xilem',bx-r*.24*math.cos(a)-t*.39*math.sin(a),bz-r*.24*math.sin(a)+t*.39*math.cos(a),'right')
 scene=tm.Scene()
 for g,ms in groups.items():
  mesh=tm.util.concatenate(ms);mesh.visual.face_colors=[int(COL[g][i:i+2],16) for i in (0,2,4)]+[255];mesh.apply_scale(.1);scene.add_geometry(mesh,node_name=g,geom_name=g)
 scene.export(P/f'batang-{kind}.glb')
 print(kind,len(bundles),'bundles',len(scene.geometry),'groups',sum(len(x.faces) for x in scene.geometry.values()),'triangles',scene.bounds)
 return anchors
if __name__=='__main__':
 all_anchors={k:build(k) for k in ['dikotil','monokotil']};(P/'anchors.json').write_text(json.dumps(all_anchors,ensure_ascii=False,indent=2))
