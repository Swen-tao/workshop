# -*- coding: utf-8 -*-
"""对按图号刚体变换的零件做静态包围盒筛选与 B-rep 公共体积核对。单位为 mm 和 mm³。"""
from collections import defaultdict,Counter
from itertools import combinations
from pathlib import Path
import sys,os,json,time
import numpy as np
import cadquery as cq
import btg as b
def loc(a):
    return cq.Location(cq.Vector(*a['p']),cq.Vector(0,0,1),a['rz'])
def check(items=None, skip=None):
    if items is None:items=b.inst
    boxes=[]; solids=[]; fails=[]; checks=0
    for item in items:
        t=loc(item)
        o=b.sh[item['part']].located(t)
        a=o.BoundingBox()
        boxes.append((a.xmin,a.ymin,a.zmin,a.xmax,a.ymax,a.zmax))
        solids.append(o)
    arr=np.array(boxes)
    for i,it in enumerate(items):
        if i==0:continue
        candidates=np.where(np.all(np.minimum(arr[:i,3:],arr[i,3:])-np.maximum(arr[:i,:3],arr[i,:3])>1e-5,axis=1))[0]
        for j in candidates:
            p=items[j];key=(p['uid'],it['uid'])
            if skip is not None and p['motion']==it['motion']:continue
            checks+=1
            common=solids[i].intersect(solids[j])
            vol=sum(abs(sol.Volume()) for sol in common.Solids())
            if vol>0.001:
                bb=common.BoundingBox()
                msg=[*key,round(vol,5),[round(v,2) for v in (bb.xmin,bb.ymin,bb.zmin,bb.xmax,bb.ymax,bb.zmax)]]
                print(msg,flush=True); fails.append(msg)
    print('items',len(items),'BRep checks',checks,'overlaps',len(fails),'xyz',arr[:,:3].min(axis=0),arr[:,3:].max(axis=0),flush=True)
    return dict(instances=len(items),pairs=checks,overlap=fails,low=arr[:,:3].min(axis=0).tolist(),high=arr[:,3:].max(axis=0).tolist())
if __name__=='__main__':
    if hasattr(b,'build'): b.build()
    else:
        for fun in ['frame','feed_y','feed_z','feed_x','grinding','rotary','press','utility','electric','guard']:
            if hasattr(b,fun):getattr(b,fun)()
    print('parts',len(b.parts),[p for p in b.parts if b.parts[p]['solids']!=1],flush=True)
    result=check()
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2),encoding='utf-8')

