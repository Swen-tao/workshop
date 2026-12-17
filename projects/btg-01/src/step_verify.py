# -*- coding: utf-8 -*-
"""从 STEP 文件回读外形、位置、拓扑、颜色和体积，对照 model.json。"""
from pathlib import Path
import cadquery as cq
import json,os,csv,sys,math
def verify(directory):
    root=Path(directory).resolve(); here=Path.cwd(); os.chdir(root)
    try:
        result=[];data=json.loads(Path('01_CAD/model.json').read_text(encoding='utf-8'))
        parts=data['parts'];instances=data['instances']
        def compare(file,expected,single=False):
            m=cq.Assembly.load(file)
            items=list(m)
            assert len(items)==len(expected),(file,len(items),len(expected))
            unmatched=expected.copy()
            max_s=max_p=max_v=max_c=max_a=0.;total=0
            for sh,nm,loc,color in items:
                k=nm.split('/')[-1];a=unmatched.pop(k);p=parts[a['part']]
                if file=='01_CAD/BTG01.step': assert '/BTG01-'+a['group']+'/' in nm
                so=sh.Solids();assert len(so)==1 and so[0].isValid() and all(s.Closed() for s in so[0].Shells()),(file,k,'topology')
                total+=1
                o=so[0];bb=o.BoundingBox();sz=(bb.xlen,bb.ylen,bb.zlen)
                max_s=max(max_s,max(abs(t-x) for t,x in zip(sz,p['size'])))
                xyz,r=loc.toTuple();max_p=max(max_p,max(abs(t-x) for t,x in zip(xyz,a['p'])))
                assert abs((r[2]-a['rz']+180)%360-180)<1e-6,(file,k,r)
                max_v=max(max_v,abs(o.Volume()-p['volume'])/p['volume'])
                assert color,(file,k,'color')
                co=color.toTuple()
                max_c=max(max_c,max(abs(co[j]-int(p['color'][1+2*j:3+2*j],16)/255) for j in range(3)))
                max_a=max(max_a,abs(co[3]-p['alpha']))
            assert not unmatched
            assert max_s<.005 and max_p<.001 and max_v<1e-5 and max_c<.001,(file,max_s,max_p,max_v,max_c)
            result.append([file,total,round(max_s,8),round(max_p,8),round(max_v,12),round(max_c,7),round(max_a,6),'通过'])
        for i,p in parts.items():
            compare('02_Parts/'+i+'.step',{i:{'part':i,'p':[0]*3,'rz':0}},True)
        print('read parts',len(result),flush=True)
        for g in data['groups']:
            compare('01_CAD/Assemblies/BTG01-'+g+'.step',{a['uid']:a for a in instances if a['group']==g})
        print('read sub-assemblies',len(result)-len(parts),flush=True)
        compare('01_CAD/BTG01.step',{a['uid']:a for a in instances})
        print('read assembly',result[-1],flush=True)
        return result
    finally:os.chdir(here)
if __name__=='__main__':
    r=verify(sys.argv[1])
    with open(sys.argv[2],'w',newline='',encoding='utf-8-sig') as fp:
        w=csv.writer(fp);w.writerow(['回读相对路径','有效实体数','最大外形差 mm','最大中心差 mm','最大相对体积差','最大颜色差','透明度差（仅记录）','几何结果']);w.writerows(r)

