# -*- coding: utf-8 -*-
"""由 STEP 生成三面正投影的可见线、隐藏线与轴测轮廓。"""
import math,sys,time,json
from pathlib import Path
from collections import Counter
import cadquery as cq
from OCP.gp import gp_Dir,gp_Ax2,gp_Pnt
from OCP.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape
from OCP.HLRAlgo import HLRAlgo_Projector
from OCP.BRepLib import BRepLib
from meshio_btg import PART,CAD,ROOT,BUILD
AXES={'front':((0,-1,0),(1,0,0)), 'left':((-1,0,0),(0,-1,0)), 'top':((0,0,1),(1,0,0)),
      'iso':((1,-1,1),(1,1,0))}
def pt(v):return (round(v.x,6),round(v.y,6))
def edge(e):
    if e.Length()<1e-5:return None
    kind=e.geomType()
    if kind=='LINE':
        a=pt(e.startPoint());b=pt(e.endPoint())
        if a==b:return None
        return ['L',*min(a,b),*max(a,b)]
    if kind=='CIRCLE':
        center=e.arcCenter();h,k=pt(center);r=e.radius()
        if e.IsClosed() or abs(2*math.pi*r-e.Length())<1e-6:return ['C',h,k,round(r,6)]
        def angle(a):return math.degrees(math.atan2(a.y-center.y,a.x-center.x))%360
        a,b,c=angle(e.startPoint()),angle(e.positionAt(.5)),angle(e.endPoint())
        if (b-a)%360>(c-a)%360:a,c=c,a
        return ['A',h,k,round(r,6),round(a,7),round(c,7)]
    pts,_=e.sample(.012)
    if not pts:return None
    if e.IsClosed():pts.append(pts[0])
    return ['P',*[pt(u) for u in pts]]
def project(sh,where):
    direction,right=AXES[where]
    alg=HLRBRep_Algo();alg.Add(sh.wrapped)
    alg.Projector(HLRAlgo_Projector(gp_Ax2(gp_Pnt(),gp_Dir(*direction),gp_Dir(*right))))
    alg.Update();alg.Hide()
    hl=HLRBRep_HLRToShape(alg)
    visible=[];hidden=[];uniq=set()
    for tag,container in (('VCompound',visible),('OutLineVCompound',visible),('Rg1LineVCompound',visible),
                           ('HCompound',hidden),('OutLineHCompound',hidden)):
        if where=='iso' and container is hidden:continue
        comp=getattr(hl,tag)()
        if comp.IsNull():continue
        BRepLib.BuildCurves3d_s(comp,1e-7)
        for e in cq.Shape.cast(comp).Edges():
            x=edge(e)
            if not x:continue
            key=str(x)
            if key not in uniq:container.append(x);uniq.add(key)
    assert visible
    return dict(v=visible,h=hidden)
def run(i):
    target=ROOT/'proj'/(i+'.json')
    if target.exists():return
    sh=cq.importers.importStep(str(BUILD/'02_Parts'/(i+'.step'))).val()
    start=time.time(); result={}
    for view in AXES:result[view]=project(sh,view)
    target.write_text(json.dumps(result,separators=(',',':')),encoding='utf-8')
    print(i,round(time.time()-start,3),[len(a['v']) for a in result.values()],flush=True)
if __name__=='__main__':
    (ROOT/'proj').mkdir(exist_ok=True)
    for i in sys.argv[1:] or PART:run(i)

