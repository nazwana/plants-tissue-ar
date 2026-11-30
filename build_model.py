import numpy as np, trimesh as tm, math, random
from PIL import Image, ImageDraw, ImageFont
from pathlib import Path
from collections import defaultdict
P=Path(__file__).parent
rng=random.Random(31); groups=defaultdict(list); scene=tm.Scene()
colors={'Epidermis':'327c73','Korteks':'a1d4ad','Empulur':'d7eee4','Xilem':'2879ad','Kambium':'e9ac39','Floem':'b3618e','Batas berkas':'6b9e86','Dinding sel':'7daea3','Lumen':'193f64','Panah':'193d32'}
def rgb(h):return [int(h[i:i+2],16) for i in (0,2,4)] + [255]
def add(m,g):groups[g].append(m)
def cyl(r,h,x,y,z,g,n=32):
 m=tm.creation.cylinder(radius=r,height=h,sections=n);m.apply_transform(tm.transformations.rotation_matrix(-math.pi/2,[1,0,0]));m.apply_translation([x,y,z]);add(m,g)
def cell(x,z,r,g,y=.77,h=.065,n=7):
 cyl(r,h,x,y,z,g,n)
def rod(a,b,r,g):
 a=np.array(a);b=np.array(b);m=tm.creation.cylinder(radius=r,segment=[a,b],sections=10);add(m,g)
def cone(a,b,r,g):
 a=np.array(a);b=np.array(b);d=b-a;m=tm.creation.cone(radius=r,height=np.linalg.norm(d),sections=16);m.apply_transform(tm.geometry.align_vectors([0,0,1],d));m.apply_translation(a);add(m,g)
# radial tissues as true rings; y is vertical
for ri,ro,g in [(0,0.48,'Empulur'),(.48,.79,'Batas berkas'),(.79,.965,'Korteks'),(.965,1,'Epidermis')]:
 if ri==0:cyl(ro,.75,0,.375,0,g,96)
 else:
  m=tm.creation.annulus(r_min=ri,r_max=ro,height=.75,sections=128);m.apply_transform(tm.transformations.rotation_matrix(-math.pi/2,[1,0,0]));m.apply_translation([0,.375,0]);add(m,g)
# cell mosaic in pith and cortex; cells protrude slightly from the section surface
for j in range(-12,13):
 for i in range(-12,13):
  x=i*.085+(j%2)*.0425;z=j*.074;r=math.hypot(x,z)
  if r<.44 or .825<r<.93:
   cell(x,z,rng.uniform(.034,.041),'Empulur' if r<.44 else 'Korteks',n=7)
for k in range(88):
 a=2*math.pi*k/88;cell(.978*math.cos(a),.978*math.sin(a),.026,'Epidermis',n=6)
# twelve bundles, xylem inward, cambium thin strip, phloem outward; exposed vessel lumens
N=12
for k in range(N):
 a=2*math.pi*k/N;u=np.array([math.cos(a),math.sin(a)]);v=np.array([-math.sin(a),math.cos(a)])
 for rad,span,g in [(.54,.085,'Xilem'),(.59,.085,'Xilem'),(.64,.089,'Kambium'),(.69,.084,'Floem'),(.74,.067,'Floem')]:
  num=5 if g!='Kambium' else 7
  for t in np.linspace(-span,span,num):
   x,z=rad*u+t*v;rr=.020 if g=='Kambium' else .027
   cell(x,z,rr,g,y=.785,h=.075,n=9)
   if g=='Xilem':cyl(.012,.004,x,.825,z,'Lumen',12)
# side epidermal texture vertical grooves (schematic)
for k in range(88):
 a=2*math.pi*k/88;x,z=.997*math.cos(a),.997*math.sin(a);rod([x,.035,z],[x,.72,z],.004,'Dinding sel')
# labels are baked textured planes with arrow meshes, not HTML overlays
font=ImageFont.truetype('/usr/share/fonts/truetype/lato/Lato-Bold.ttf',42)
def label(text,center,w):
 x,z=center;h=.16;y=.91
 im=Image.new('RGBA',(512,128),(255,255,255,255));d=ImageDraw.Draw(im);d.rounded_rectangle((3,3,509,125),radius=19,fill='#f6fff9',outline='#28584a',width=5)
 bb=d.textbbox((0,0),text,font=font); d.text(((512-(bb[2]-bb[0]))/2,(128-(bb[3]-bb[1]))/2-bb[1]),text,font=font,fill='#183d34')
 verts=[[x-w/2,y,z+h/2],[x+w/2,y,z+h/2],[x+w/2,y,z-h/2],[x-w/2,y,z-h/2]]
 m=tm.Trimesh(vertices=verts,faces=[[0,1,2],[0,2,3]],process=False)
 mat=tm.visual.material.PBRMaterial(baseColorTexture=im,roughnessFactor=.9,metallicFactor=0,doubleSided=True)
 m.visual=tm.visual.TextureVisuals(uv=np.array([[0,0],[1,0],[1,1],[0,1]]),material=mat)
 m.apply_scale(.1);scene.add_geometry(m,node_name="Label: "+text,geom_name="Label: "+text)
def annotation(text,center,target,w=.72):
 label(text,center,w);x,z=center;tx,tz=target
 # nearest edge of plaque
 d=np.array([tx-x,tz-z]); v=d/np.linalg.norm(d);t=min((w/2)/max(abs(v[0]),1e-8),.08/max(abs(v[1]),1e-8));start=np.array([x,z])+v*t
 end=np.array([tx,tz]);before=end-v*.062
 rod([start[0],.89,start[1]],[before[0],.89,before[1]],.009,'Panah');cone([before[0],.89,before[1]],[end[0],.89,end[1]],.025,'Panah')
annotation('Epidermis',(-1.48,-.76),(-.88,-.43),.66)
annotation('Parenkim korteks',(-1.55,-.38),(-.87,-.13),.93)
annotation('Parenkim empulur',(-1.55,.15),(-.26,.05),1.02)
annotation('Berkas pengangkut',(-1.53,.85),(-.52,.34),1.03)
annotation('Floem',(1.45,-.65),(.69*math.cos(-math.pi/6),.69*math.sin(-math.pi/6)),.50)
annotation('Kambium',(1.48,-.23),(.64,0),.65)
annotation('Xilem',(1.43,.30),(.54*math.cos(math.pi/6),.54*math.sin(math.pi/6)),.48)
for name,ms in groups.items():
 m=tm.util.concatenate(ms);m.visual.face_colors=rgb(colors[name]);m.apply_scale(.1);scene.add_geometry(m,node_name=name,geom_name=name)
scene.export(P/'batang-dikotil.glb')
print('geometries',len(scene.geometry),'bounds',scene.bounds.tolist())
