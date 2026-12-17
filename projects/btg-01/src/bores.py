from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopAbs import TopAbs_REVERSED
import cadquery as cq
from meshio_btg import *
import csv
rows=[]
data={}
def q(x):return round(x,4) or 0
for i,p in PART.items():
    sh=cq.importers.importStep(str(BUILD/'02_Parts'/(i+'.step'))).val()
    vv=[]
    for f in sh.Faces():
        if f.geomType()!='CYLINDER' or f.wrapped.Orientation()!=TopAbs_REVERSED:continue
        ad=BRepAdaptor_Surface(f.wrapped)
        cyl=ad.Cylinder();d=cyl.Axis().Direction()
        if ad.LastUParameter()-ad.FirstUParameter()<math.tau-1e-5:continue
        v=abs(ad.LastVParameter()-ad.FirstVParameter())
        if abs(f.Area()-math.tau*cyl.Radius()*v)>.0001:continue
        k=int(np.argmax(abs(np.asarray(d.Coord()))))
        if abs(d.Coord()[k])<.999999:continue
        xyz=[q(k) for k in f.Center().toTuple()]
        vv.append(['XYZ'[k],q(2*cyl.Radius()),*xyz,q(v),q(xyz[k]-v/2),q(xyz[k]+v/2)])
    if vv:
        data[i]=sorted(vv,key=lambda j:(j[0],-j[1],j[4],j[3],j[2]))
        for k,row in enumerate(data[i],1):rows.append([i,p['name'],k,*row])
Path('boremap.json').write_text(json.dumps(data,indent=1),encoding='utf8')
with (CAD/'bores.csv').open('w',newline='',encoding='utf-8-sig') as fp:
    w=csv.writer(fp);w.writerow(['图号','名称','内圆柱段序号','轴方向','直径 mm','局部中心 X mm','局部中心 Y mm','局部中心 Z mm','轴段长度 mm','轴向坐标下界 mm','轴向坐标上界 mm']);w.writerows(rows)
print('count',len(rows),'on',len(data),'part ids')

