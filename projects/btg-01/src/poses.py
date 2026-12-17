# -*- coding: utf-8 -*-
"""BTG-01 参考姿态几何核对。只检查离散刚性实体，不做运动路径、安全或负载论证。"""
import json,sys,math,time,itertools,copy
from pathlib import Path
import numpy as np
import btg as b
import inspect_fit as ck
def pose(items,x,y,z,theta):
    out=[]
    for src in items:
        a=dict(src); role=a['motion'];u,v,w=a['p']
        if role in ('y','yz','xyz'): v+=y-b.P['y']
        if role in ('yz','xyz'):w+=z-b.P['z']
        if role=='xyz':u-=x-b.P['x_retract']
        if role=='turn':
            u,v,w=b.rot((u,v,w),theta-b.idx); a['rz']+=theta-b.idx
        a['p']=(u,v,w);out.append(a)
    return out
def run():
    b.build()
    # 导出 GLB 后 OCCT 会保留三角化缓存。先清空，以免扩大精确曲面的预筛包围盒。
    from OCP.BRepTools import BRepTools
    for q in b.sh.values():BRepTools.Clean_s(q.wrapped)
    assert b.W==b.D==600
    b.sh['REF']=b.box(b.W,b.D,b.H)
    all_items=b.inst+[dict(part='REF',group='REF',motion='turn',uid='REF',p=(0,0,b.fixture+b.H*.5),rz=b.idx)]
    out=[]
    t=b.TR
    cases=[(b.P['x_retract'],b.Y0,b.H0,b.idx)]+list(itertools.product([0],[-t['y_half'],0,t['y_half']],[t['z_low'],t['z_high']],[0]))
    cases+=list(itertools.product([t['retract_max']],[0],[b.H0],[0,15,30,45,60,75,90]))
    cases+=list(itertools.product([t['retract_max']],[-t['y_half'],t['y_half']],[t['z_low'],t['z_high']],[45]))
    for k,(x,y,z,a) in enumerate(cases):
        print('case',k+1,x,y,z,a,flush=True)
        items=pose(all_items,x,y,z,a); stats=ck.check(items,skip=None if not k else True)
        loc=lambda a:b.sh[a['part']].located(ck.loc(a))
        belt=loc(next(a for a in items if a['part']=='E20'))
        stats['belt_to_ref']=round(belt.distance(loc(items[-1])),6)
        stats.update(retraction=x,y=y,z=z,angle=a);out.append(stats)
        print('belt-to-reference',stats['belt_to_ref'],flush=True)
    print('pairs',sum(s['pairs'] for s in out),'fails',sum(len(s['overlap']) for s in out))
    return out
if __name__=='__main__':
    results=run()
    if len(sys.argv)>1: Path(sys.argv[1]).write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding='utf8')
    if any(r['overlap'] for r in results):sys.exit(1)

