# -*- coding: utf-8 -*-
"""从 STEP 提取圆柱面并核对 R01 关键接口共轴情况。仅核对名义位置。"""
import os,sys,math,json,csv
from pathlib import Path
from collections import defaultdict
import cadquery as cq
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopAbs import TopAbs_REVERSED

# 正值为外圆，负值为内圆。按各图号的对应轴线比较，包括被其它特征局部裁去的圆柱面。
sets=[
 ('调平支承','Z',8,{'A04':-24,'A06':24,'A07':-24}),
 ('横移丝杠','Y',1,{'B02':25,'B03':-25,'B06':-25}),
 ('底板与横移滑块','Z',16,{'B05':-11,'B07':-11}),
 ('升降丝杠','Z',1,{'C05':32,'C06':-32,'C10':-32}),
 ('鞍板与升降滑块','X',8,{'C09':-11,'C11':-11}),
 ('径向丝杠','X',1,{'D03':20,'D04':-20,'D07':-20}),
 ('挂板与进给滑块','Y',8,{'D06':-9,'D08':-9,'S01':8}),
 ('挂板与承载隔柱','Y',3,{'D08':-11,'E02':-11,'E01':-11,'S02':10,'E21':-29}),
 ('砂带电机安装','Y',4,{'E03':-11,'E01':-11,'S03':10}),
 ('主动轮与轴伸','Y',1,{'E05':28,'E06':-28,'E07':-28}),
 ('接触轮胶圈','Y',1,{'E08':146,'E09':-146}),
 ('接触轮轴承外径','Y',1,{'E08':-52,'E10':52}),
 ('接触轮支承轴','Y',1,{'E10':-25,'E11':-25,'E12':25,'E13':-25}),
 ('接触轮轴与侧板','Y',1,{'E01':-30,'E12':30}),
 ('张紧轮与轴承组','Y',1,{'E14':-42,'E15':42}),
 ('张紧轮轴与滑座','Y',1,{'E15':-20,'E16':20,'E17':-20}),
 ('回转支承立座','Z',4,{'F01':-13,'F04':-13,'S04':12}),
 ('回转支承内外圈','Z',1,{'F05':-392,'F06':392}),
 ('回转传动法兰','Z',6,{'F07':-12,'F08':-12}),
 ('工作盘与上下法兰','Z',8,{'F08':-13,'F09':-13,'F10':-13}),
 ('顶压缸法兰','Z',4,{'G01':-14,'G02':-14}),
 ('顶压缸与让位孔','Z',1,{'G01':-94,'G02':130,'G03':56,'K07':-250}),
 ('上压盘连接座','Z',8,{'G06':-11,'G07':-11}),
 ('柜背进线与接头','Y',5,{'J01':-30,'J03':30}),
 ('按钮孔与安装座','Y',4,{'J10':-22,'J15':22}),
 ('柜门锁孔','Y',2,{'J10':-24,'J11':24}),
 ('后封板与集尘管','Y',1,{'K05':-150,'K06':-150})
]
def run(folder,output):
    orig=Path.cwd();folder=Path(folder).resolve()
    dest=Path(output).resolve()
    os.chdir(folder)
    try:
        manifest=json.loads(Path('01_CAD/model.json').read_text(encoding='utf8'))
        reg=defaultdict(list);wanted={k for n,d,c,m in sets for k in m}
        pos=defaultdict(list);tab=[]
        for a in manifest['instances']:
            assert a['rz']==0
            pos[a['part']].append(a)
        for id in sorted(wanted):
            sh=cq.importers.importStep('02_Parts/'+id+'.step').val()
            for f in sh.Faces():
                if f.geomType()!='CYLINDER':continue
                c=BRepAdaptor_Surface(f.wrapped).Cylinder()
                vec=c.Axis().Direction().Coord()
                k=max(range(3),key=lambda i:abs(vec[i]))
                if abs(vec[k])<.9999999:continue
                d=round(c.Radius()*2,5)*(-1 if f.wrapped.Orientation()==TopAbs_REVERSED else 1)
                pt=c.Location().Coord()
                for a in pos[id]:
                    point=tuple(pt[i]+a['p'][i] for i in range(3) if i!=k)
                    reg[id,'XYZ'[k],d].append((point,a['uid']))
        for j,(name,ax,count,features) in enumerate(sets,1):
            sets0=[reg[id,ax,d] for id,d in features.items()]
            points=[]
            for p,_ in sets0[0]:
                if any(math.dist(p,r)<1e-5 for r in points):continue
                if all(any(math.dist(p,q)<.001 for q,uid in row) for row in sets0):points.append(p)
            assert len(points)==count,(name,len(points),count,sets0)
            feature_note=' / '.join(i+(' 孔' if d<0 else ' 外圆')+str(abs(d)) for i,d in features.items())
            for k,p in enumerate(sorted(points),1):
                records=[(u,math.dist(p,q)) for row in sets0 for q,u in row if math.dist(p,q)<.001]
                max_error=max(err for u,err in records)
                labels=' / '.join(sorted(set(u for u,err in records)))
                values=iter(p);at=['' if a==ax else round(next(values),6) or 0 for a in 'XYZ']
                tab.append([j,name,k,ax,*at,feature_note,labels,round(max_error,8)])
        with dest.open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow(['组号','接口名称','组内序号','轴向','X / mm','Y / mm','Z / mm','圆柱面名义直径 / mm','相关实例','相对首件轴线最大偏移 / mm']);w.writerows(tab)
        print(len(sets),'interfaces',len(tab),'matched axes, max shift',max(t[-1] for t in tab),'mm')
        return tab
    finally:os.chdir(orig)
if __name__=='__main__':run(sys.argv[1],sys.argv[2])

