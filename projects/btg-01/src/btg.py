# -*- coding: utf-8 -*-
"""BTG-01 参数化空间参考模型。运行 python btg.py --out 新目录。
需 Python 3.12 与 CadQuery 2.6.1。命名、尺寸、分组均由本文件与 parameters.json 定义。
非加工依据。设想尺寸仅用于空间讨论，修改后重新核对干涉及行程。
"""
from __future__ import annotations
import argparse,sys,math,json,time,csv,struct,os
from math import hypot,sqrt,pi,atan2,acos,sin,cos,degrees,radians
from pathlib import Path
from collections import OrderedDict,Counter,defaultdict
import cadquery as cq
import numpy as np
ROOT=Path(__file__).resolve().parent
PARAM=json.loads((ROOT/'parameters.json').read_text(encoding='utf-8-sig'))
S=PARAM['spec']; K=PARAM['belt']; F=PARAM['layout']; P=PARAM['pose']; TR=PARAM['travel_study']
wall=5
X0=F['base_left'];X1=F['base_right']; Y=F['half_depth']; Z=F['post_top']; top=F['deck_z']
W=S['work_width'];D=S['work_length']; H=S['processing_height']; fixture=F['fixture_z']
H0=P['z'];Y0=P['y'];Xc=-W/2-K['contact_diameter']/2-K['thickness']-P['x_retract']
idx=P['index_deg'];sup=fixture+H
assert TR['z_low']<=H0<=TR['z_high'] and abs(Y0)<=TR['y_half'] and 0<=P['x_retract']<=TR['retract_max']
assert abs(idx%90)<1e-7 or P['x_retract']>=math.hypot(W,D)/2-W/2
# 名称均为模型建议，未给出牌号和品牌时不模拟铭牌。
colors={
 'blue':'#126397','edge':'#114872','brt':'#2883B1','dark':'#273642','cast':'#415363',
 'rubber':'#1D252C','al':'#B4C4CD','steel':'#8496A2','shine':'#D4DBDC','teal':'#168C82',
 'sand':'#80452E','guard':'#EDAB32','gold':'#C79649','red':'#D93632','green':'#19A66F',
 'shell':'#CAD0CC','face':'#E2E6E3','ink':'#101F2C','display':'#105E76',
 'cyan':'#63CBD9','white':'#F3F5F4','clear':'#9FDBE2','orange':'#E36A32','black':'#202D34'
}
groups=OrderedDict(); parts=OrderedDict(); sh={}; inst=[]; count=Counter(); base=(0,0,0,0)
axis={'X':(1,0,0),'Y':(0,1,0),'Z':(0,0,1)}
pred='方案拟定'; spec='规格约束'; pack='接口占位'; motion='fixed'
tube_m='矩形钢管'; str_m='结构钢'; alu='铝合金'; buy='外购件 / 简化'; ss='钢材'; seal='弹性体'; cpl='组合件 / 简化'
def n(v):
    return ('%.3f'%v).rstrip('0').rstrip('.')
def xyz(a):
    return tuple(round(v,6) for v in a)
def rot(p,a):
    x,y,z=p; u=round(cos(radians(a)),11); v=round(sin(radians(a)),11)
    return (x*u-y*v,x*v+y*u,z)
def addp(a,b):return tuple(i+j for i,j in zip(a,b))
def group(g,title,origin=(0,0,0),angle=0):
    global base,gid,motion
    motion='fixed'; gid=g; base=(*origin,angle)
    groups[g]={'name':title,'origin':origin,'rz':angle}
def defp(i,title,material,col,details,source,make,kind='自制参考',alpha=1):
    if i in parts: return
    o=make() if callable(make) else make
    if isinstance(o,cq.Workplane):o=o.val()
    if not isinstance(o,cq.Shape):raise TypeError(i)
    solids=o.Solids()
    if len(solids)==1:o=solids[0]
    if not solids or not o.isValid(): raise ValueError('实体拓扑无效 '+i)
    bb=o.BoundingBox()
    mid=xyz(((bb.xmin+bb.xmax)/2,(bb.ymin+bb.ymax)/2,(bb.zmin+bb.zmax)/2))
    size=xyz((bb.xlen,bb.ylen,bb.zlen))
    sh[i]=o.translate(tuple(-v for v in mid))
    parts[i]={'id':i,'name':title,'material':material,'color':colors[col],'alpha':alpha,'detail':details,
        'source':source,'kind':kind,'size':size,'mid':mid,'volume':round(o.Volume(),5),'solids':len(solids)}
def put(i,x=0,y=0,z=0,rz=0,ex=(0,0,0)):
    count[i]+=1
    o=base[:3]; aa=base[3]
    pos=addp(o,rot(addp((x,y,z),rot(parts[i]['mid'],rz)),aa))
    inst.append({'uid':i+'-'+str(count[i]).zfill(3),'part':i,'group':gid,'p':xyz(pos),
        'rz':(aa+rz)%360,'exp':xyz(rot(ex,aa)),'motion':motion})
def box(dx,dy,dz,x=0,y=0,z=0,r=0,edge='Z'):
    w=cq.Workplane('XY').box(dx,dy,dz)
    if r>0:w=w.edges('|'+edge).fillet(r)
    return w.val().translate((x,y,z))
def cy(d,ln,ax='Z',x=0,y=0,z=0):
    a=axis[ax]; pt=(x,y,z)
    return cq.Solid.makeCylinder(d/2,ln,tuple(t-u*ln/2 for t,u in zip(pt,a)),a)
def ring(od,di,l,ax='Z',x=0,y=0,z=0):
    return cy(od,l,ax,x,y,z).cut(cy(di,l+2,ax,x,y,z))
def tube(dx,dy,dz,ax,t=wall,r=5):
    a=[dx,dy,dz]; ind='XYZ'.index(ax)
    b=[v+2 if j==ind else v-2*t for j,v in enumerate(a)]
    return box(*a,r=r,edge=ax).cut(box(*b,r=max(0.5,r-t),edge=ax))
def poly_y(xzs,y0,t):
    return cq.Workplane('XZ',origin=(0,y0+t,0)).polyline(xzs).close().extrude(t).val()
def slotz(length,di,dy,x,y,z):
    return cq.Workplane('XZ',origin=(x,y+dy/2,z)).slot2D(length,di,90).extrude(dy).val()
def join(*os):
    if len(os)==1:return os[0]
    return os[0].fuse(*os[1:]).clean()
def sub(obj,*os):
    return obj.cut(*os).clean() if os else obj
def radial(od,l,ax,pcd,num,x=0,y=0,z=0,phi=0):
    pts=[]
    for k in range(num):
        a=phi+2*pi*k/num; u=pcd*cos(a)/2;v=pcd*sin(a)/2
        pt={'X':(x,y+u,z+v),'Y':(x+u,y,z+v),'Z':(x+u,y+v,z)}[ax]
        pts.append(cy(od,l,ax,*pt))
    return pts
def polybolt(d,ln,across,h,ax='Z',socket=0):
    # 螺纹用光杆包络。原点为头部承压面，头部位于正轴侧。
    b=cy(d,ln,'Z',z=-ln/2)
    if socket:
        hd=cy(across,h,'Z',z=h/2)
        cut=cq.Workplane('XY',origin=(0,0,h*.4)).polygon(6,socket*2/sqrt(3)).extrude(h).val()
        hd=hd.cut(cut)
    else:hd=cq.Workplane('XY').polygon(6,across*2/sqrt(3)).extrude(h).val()
    b=join(b,hd)
    if ax=='Y':return b.rotate((0,0,0),(1,0,0),-90)
    if ax=='X':return b.rotate((0,0,0),(0,1,0),90)
    return b

def kin(name):
    global motion
    motion=name
def frame():
    group('A','底座与调平支承')
    length=X1-X0; span=Y*2-220; mid=(X1+X0)/2
    assert top==250 and Y>=735 and X1>=1260 and X0<=-1580 and Z>=2370
    defp('A01','底座纵梁',tube_m,'blue',f'100 × 140 × 6，净长 {n(length)}|外圆角 R8，内部 88 × 128',pred,lambda:tube(length,100,140,'X',6,8))
    defp('A02','底座横梁',tube_m,'blue',f'100 × 140 × 6，净长 {n(span)}|外圆角 R8，内部 88 × 128',pred,lambda:tube(100,span,140,'Y',6,8))
    defp('A03','工作台面板',str_m,'cast',f'板厚 20，四角 R8|长 {n(length)}，宽 {n(Y*2)}，基准高 {top}',pred,lambda:box(length,Y*2,20,r=8))
    defp('A04','调平支脚底盘',str_m,'steel','底盘 Ø112 × 16，底面至顶面 32|中部凸台 Ø68 × 16，盲孔 Ø24 深 18',pred,
        lambda:sub(join(cy(112,16,z=8),cy(68,16,z=24)),cy(24,20,z=24)))
    defp('A05','支脚减振垫',seal,'rubber','Ø112 × 6，平垫型|硬度与承载未指定',pred,lambda:cy(112,6),'外购简化')
    defp('A06','调平螺柱',ss,'shine','Ø24 × 70，下端插入 18|螺纹用光杆包络',pred,lambda:cy(24,70),'标准件简化')
    defp('A07','调平六角锁母',ss,'al','对边 36，厚 19|通孔 Ø24，螺纹简化',pred,
        lambda:sub(cq.Workplane('XY').polygon(6,72/sqrt(3)).extrude(19).val(),cy(24,22,z=9.5)),'标准件简化')
    defp('A08','底座前后封板',str_m,'edge',f'净长 {n(length-60)}，高 120|厚 3，角 R6，安装孔待定',pred,
        lambda:box(length-60,3,120,r=6,edge='Y'))
    for d in (-1,1):
        y=(Y-60)*d
        put('A01',mid,y,160,ex=(0,d*290,-155))
        put('A08',mid,(Y-8.5)*d,160,ex=(0,460*d,-155))
        for x in (X0+106,-535,390,X1-106):
            put('A04',x,y,6,ex=(0,d*240,-420))
            put('A05',x,y,3,ex=(0,d*240,-480))
            put('A06',x,y,55,ex=(0,d*240,-325))
            put('A07',x,y,71,ex=(0,d*240,-247))
    for x in (X0+50,-1200,-670,-184,184,696,X1-50):
        put('A02',x,0,160,ex=(0,0,-165))
    put('A03',mid,0,240,ex=(0,0,90))
def feed_y():
    group('B','Y 轴横移底滑台')
    defp('B01','底滑台直线导轨',buy,'al','截面 30 × 24，长 1170|15 × Ø9 通孔，孔距 75，端距 60',pred,
        lambda:sub(box(30,1170,24,r=2,edge='Y'),*[cy(9,26,'Z',0,a) for a in range(-525,526,75)]),'外购简化')
    for x in (-1460,-1170):put('B01',x,0,262,ex=(-50 if x<-1300 else 55,0,-120))
    defp('B02','横移滚珠丝杠',buy,'steel','Ø25 × 1070，轴向 Y|滚道及轴颈简化',pred,lambda:cy(25,1070,'Y'),'外购简化')
    defp('B03','横移端轴承座',buy,'dark','78 × 44 × 64，R5|孔 Ø25，距底面 34',pred,lambda:sub(box(78,44,64,z=-2,r=5,edge='Y'),cy(25,46,'Y')),'外购简化')
    defp('B04','横移驱动组件',buy,'cast','端面 64 方，角 R5，外伸 124|壳体 Ø62，输出轴沿 Y',pred,
        lambda:join(box(64,12,64,y=-6,r=5,edge='Y'),cy(62,100,'Y',y=-62),cy(52,12,'Y',y=-118)),'外购简化')
    put('B02',-1315,0,284,ex=(0,0,-76))
    for d in (-1,1):put('B03',-1315,513*d,284,ex=(0,d*150,-80))
    put('B04',-1315,-535,284,ex=(0,-285,-80))
    kin('y')
    defp('B05','横移滑块',buy,'teal','74 × 100 × 44，R4|4 × Ø11，孔距 44 × 60',pred,
        lambda:sub(box(74,100,44,r=4),*[cy(11,46,'Z',u,v) for u in [-22,22] for v in [-30,30]]),'外购简化')
    defp('B06','横移螺母座',buy,'gold','76 × 76 × 66，R4|孔 Ø25，中心距安装面 34',pred,
        lambda:sub(box(76,76,66,z=1,r=4,edge='Y'),cy(25,80,'Y')),'外购简化')
    defp('B07','立柱安装底板',str_m,'blue','厚 30，420 × 566，R12|4 组孔，组心距 290 × 380|每组 4 × Ø11，孔距 44 × 60',pred,
        lambda:sub(box(420,566,30,r=12),*[cy(11,32,'Z',a+u,b+v) for a in [-145,145] for b in [-190,190] for u in [-22,22] for v in [-30,30]]))
    for x in (-1460,-1170):
        for d in (-1,1):put('B05',x,Y0+d*190,296,ex=(0,d*65,35))
    put('B06',-1315,Y0,284,ex=(0,0,25))
    put('B07',-1315,Y0,333,ex=(0,0,145))
def feed_z():
    group('C','Z 轴升降立柱', (0,Y0,0))
    kin('y')
    defp('C01','升降箱形立柱',tube_m,'blue','截面 240 × 480，壁厚 12|外圆角 R14，内腔 216 × 456',pred,
        lambda:tube(240,480,1820,'Z',12,14))
    put('C01',-1340,0,1258,ex=(-280,0,0))
    defp('C02','立柱上封板',str_m,'edge','240 × 480 × 12|轮廓圆角 R14',pred,lambda:box(240,480,12,r=14))
    put('C02',-1340,0,2174,ex=(-250,0,215))
    defp('C03','立柱三角筋板',str_m,'blue','直角边 100 × 210，厚度 12|支承面与立柱外侧相接',pred,lambda:poly_y([(0,0),(100,0),(0,210)],-6,12))
    for d in (-1,1):put('C03',-1220,d*224,348,ex=(-95,d*140,0))
    defp('C04','竖直直线导轨',buy,'shine','截面 24 × 32，高 1740|23 × Ø9，间距 75，端距 45',pred,
        lambda:sub(box(24,32,1740,r=2,edge='Z'),*[cy(9,26,'X',0,0,w) for w in range(-825,826,75)]),'外购简化')
    for d in (-1,1):put('C04',-1208,d*156,1250,ex=(-80,d*90,0))
    defp('C05','升降滚珠丝杠',buy,'steel','Ø32 × 1800，轴向 Z|滚道及两端细节简化',pred,lambda:cy(32,1800),'外购简化')
    defp('C06','升降轴承座',buy,'dark','90 × 104 × 58，R6|中心通孔 Ø32，轴向 Z',pred,lambda:sub(box(90,104,58,r=6),cy(32,62)),'外购简化')
    defp('C07','升降驱动组件',buy,'cast','法兰 90 × 110，厚 14|壳体 Ø88，外伸 154，轴向 Z',pred,
        lambda:join(box(90,110,14,z=7,r=6),cy(88,128,z=78),cy(69,12,z=148)),'外购简化')
    defp('C08','升降联轴节',buy,'al','外径 60，长 42|轴端按连接包络处理',pred,lambda:cy(60,42),'外购简化')
    put('C05',-1175,0,1254,ex=(35,0,0))
    for d in [-1,1]:put('C06',-1175,0,1254+871*d,ex=(25,0,d*145))
    put('C07',-1175,0,2196,ex=(25,0,336))
    put('C08',-1175,0,2175,ex=(25,0,213))
    kin('yz')
    defp('C09','升降滑块',buy,'teal','66 × 78 × 100，R6|2 × Ø11，孔距 52，孔轴 X',pred,
        lambda:sub(box(66,78,100,r=6,edge='X'),*[cy(11,68,'X',0,0,w) for w in [-26,26]]),'外购简化')
    defp('C10','升降螺母座',buy,'gold','90 × 82 × 90，R6|中心孔 Ø32，轴向 Z',pred,lambda:sub(box(90,82,90,r=6),cy(32,96)),'外购简化')
    defp('C11','升降鞍板',str_m,'cast','厚 34，宽 500，高 360，R12|8 × Ø11，Y 为 ±156|Z 为 ±84、±136',pred,
        lambda:sub(box(34,500,360,r=12,edge='X'),*[cy(11,36,'X',0,v,w) for v in [-156,156] for w in [-136,-84,84,136]]))
    for d in [-1,1]:
        for a in [-1,1]:put('C09',-1163,d*156,H0+a*110,ex=(120,d*90,60*a))
    put('C10',-1175,0,H0,ex=(136,0,0))
    put('C11',-1113,0,H0,ex=(259,0,0))


studs=[(-394,-92),(-394,112),(-60,173)]
def feed_x():
    group('D','X 轴进给悬臂',(0,Y0,H0))
    kin('yz')
    defp('D01','进给悬臂梁',tube_m,'blue','长 626，截面 68 × 320|壁厚 8，外角 R10，内角 R2',pred,
        lambda:tube(626,68,320,'X',8,10))
    put('D01',-783,216,0,ex=(0,240,0))
    defp('D02','径向直线导轨',buy,'shine','长 590，截面 24 × 26|8 × Ø8，节距 75，端距 32.5',pred,
        lambda:sub(box(590,24,26,r=2,edge='X'),*[cy(8,26,'Y',u*75) for u in np.arange(-3.5,4,1)]),'外购简化')
    for d in (-1,1):put('D02',-775,170,d*98,ex=(0,156,d*62))
    defp('D03','径向滚珠丝杠',buy,'steel','Ø20 × 466，轴向 X|螺纹及轴端简化',pred,lambda:cy(20,466,'X'),'外购简化')
    defp('D04','进给轴承座',buy,'dark','36 × 76 × 68，R5|中心通孔 Ø20，轴向 X',pred,
        lambda:sub(box(36,76,68,r=5,edge='X'),cy(20,39,'X')),'外购简化')
    defp('D05','进给驱动组件',buy,'cast','法兰 74 方，厚 12|壳体 Ø70，外伸 130，轴向 X',pred,
        lambda:join(box(12,74,74,x=-6,r=6,edge='X'),cy(70,110,'X',x=-67),cy(57,8,'X',x=-126)),'外购简化')
    put('D03',-733,144,0,ex=(0,96,0))
    for d in (-1,1):put('D04',-733+215*d,144,0,ex=(135*d,98,0))
    put('D05',-966,144,0,ex=(-210,98,0))
    kin('xyz')
    defp('D06','进给滑块',buy,'teal','70 × 52 × 56，R4|2 × Ø9，孔距 38，轴向 Y',pred,
        lambda:sub(box(70,52,56,r=4,edge='Y'),*[cy(9,54,'Y',v) for v in (-19,19)]),'外购简化')
    for d in (-1,1):
        for a in (-315,-135):put('D06',Xc+a,132,d*98,ex=(a+220,-22,d*68))
    defp('D07','进给螺母座',buy,'gold','60 × 76 × 56，R5|中心 Ø20 通孔，轴向 X',pred,lambda:sub(box(60,76,56,r=5,edge='X'),cy(20,62,'X')),'外购简化')
    put('D07',Xc-225,144,0,ex=(0,-27,0))
    defp('D08','磨头挂板',str_m,'edge','厚 24，宽 400，高 324，角 R12|4 组双孔 Ø9，组距 180 × 196|节距 38，低于板心 28，另 3 × Ø11',pred,
        lambda:sub(box(400,24,324,z=28,r=12,edge='Y'),*[cy(9,28,'Y',x+u,0,z) for x in (-90,90) for u in (-19,19) for z in (-98,98)],*[cy(11,26,'Y',x+225,0,z) for x,z in studs]))
    put('D08',Xc-225,94,0,ex=(0,-160,0))
    defp('S01','挂板内六角螺钉',ss,'steel','M8 × 50，头部 Ø13 × 8|内六角对边 6，螺纹简化',pred,
        lambda:polybolt(8,50,13,8,'Y',6).rotate((0,0,0),(1,0,0),180),'标准件简化')
    for a in (-315,-135):
        for off in (-19,19):
            for d in (-1,1):put('S01',Xc+a+off,82,d*98,ex=(0,-280,d*75))
def belt_path():
    # 三圆外公切线，按逆时针连接。半厚处为本模型计算周长的参考线。
    t=K['thickness']; bw=S['belt_width']
    radii=[K[s+'_diameter']/2+t/2 for s in ('drive','contact','tension')]
    def solve(z):
        pts=[(K['drive_x'],0),(0,0),(K['tension_x'],z)]
        alpha=[]; lines=[]
        for j in range(3):
            x1,z1=pts[j];x2,z2=pts[(j+1)%3]; dr=radii[j]-radii[(j+1)%3]
            d=hypot(x2-x1,z2-z1)
            assert d>radii[j]+radii[(j+1)%3]
            alpha.append(atan2(z2-z1,x2-x1)-acos(dr/d))
            lines.append(sqrt(d*d-dr*dr))
        wraps=[(alpha[j]-alpha[j-1])%(2*pi) for j in range(3)]
        assert abs(sum(wraps)-2*pi)<1e-8
        arcs=[r*a for r,a in zip(radii,wraps)]
        return dict(centers=pts,ref_radii=radii,normal_angles=alpha,tangent=lines,wrap_deg=list(map(degrees,wraps)),
                    arcs=arcs,length=sum(arcs)+sum(lines),thickness=t,width=bw)
    a,b=K['tension_z_range']; aim=S['belt_perimeter']
    if not solve(a)['length']<=aim<=solve(b)['length']:raise ValueError('张紧行程与指定带长不匹配')
    for _ in range(56):
        m=(a+b)*.5
        if solve(m)['length']<aim:a=m
        else:b=m
    return solve((a+b)/2)
path_info=belt_path()
def belt_wire(offset,y):
    pts=path_info['centers']; alpha=path_info['normal_angles']
    r=path_info['ref_radii']; ed=[]
    def pt(i,a):
        return cq.Vector(pts[i][0]+(r[i]+offset)*cos(a),y,pts[i][1]+(r[i]+offset)*sin(a))
    for i in range(3):
        a=alpha[i-1]; b=a+(alpha[i]-a)%(2*pi)
        ed.append(cq.Edge.makeThreePointArc(pt(i,a),pt(i,(a+b)*.5),pt(i,b)))
        ed.append(cq.Edge.makeLine(pt(i,b),pt((i+1)%3,b)))
    return cq.Wire.assembleEdges(ed)
def belt_shape():
    bw=S['belt_width'];t=K['thickness']
    s=cq.Solid.extrudeLinear(belt_wire(t/2,-bw/2),[belt_wire(-t/2,-bw/2)],(0,bw,0))
    assert abs(s.Volume()-bw*t*S['belt_perimeter'])<1e-3
    return s


def grinding():
    group('E','三轮砂带磨头',(Xc,Y0,H0))
    kin('xyz')
    (ax,az),(bx,bz),(cx,cz)=path_info['centers']
    da=K['drive_diameter']; db=K['contact_diameter']; dc=K['tension_diameter']
    side=[(-426,-116),(38,-116),(38,100),(-47,224),(-230,224),(-426,149)]
    def backbone():
        return sub(poly_y(side,-58,18),cy(46,22,'Y',ax,-49,az),cy(30,22,'Y',0,-49,0),
            *radial(11,22,'Y',156,4,ax,-49,az,pi/4),
            slotz(58,20,22,cx,-49,169),
            *[cy(11,22,'Y',x,-49,z) for x,z in studs],
            box(148,22,42,x=-145,y=-49,z=-67,r=12,edge='Y'),
            poly_y([(-354,107),(-238,68),(-213,113),(-213,187)],-61,24),
            poly_y([(-132,99),(-132,166),(-7,62),(-52,38)],-61,24))
    defp('E01','磨头承载侧板',str_m,'edge','厚 18，接触轮轴孔为定位基准|驱动孔 Ø46，4 × Ø11 均布 Ø156|轴孔 Ø30，张紧槽 20 × 58',pred,backbone)
    put('E01',ex=(0,-168,0))
    defp('E02','承载隔柱',ss,'steel','Ø26 × 122，中心孔 Ø11|跨接磨头侧板与挂板',pred,lambda:ring(26,11,122,'Y'))
    defp('S02','隔柱连接螺钉',ss,'shine','M10 × 160，头径 16，高 10|内六角对边 8，螺纹简化',pred,
         lambda:polybolt(10,160,16,10,'Y',8).rotate((0,0,0),(1,0,0),180),'标准件简化')
    for x,z in studs:
        put('E02',x,21,z,ex=(0,188,0))
        put('S02',x,-58,z,ex=(0,-420,0))
    defp('E03','砂带驱动电机',buy,'cast',f"{n(S['belt_motor_kW'])} kW，外形与安装尺寸拟定|止口端法兰 Ø190 × 16，孔距圆 Ø156|4 × Ø11，首孔与 X 轴成 45°",spec,lambda:motor_y(),'外购简化')
    put('E03',ax,-58,az,ex=(-200,-454,0))
    defp('E04','电机风罩',buy,'steel','外径 174，高 36，壁厚 4|内端 Ø142 止口，背面 3 圈 Ø9|孔距圆 Ø66、100、138',pred,
        lambda:sub(cy(174,36,'Y',y=-18),cy(166,28,'Y',y=-18),cy(142,9,'Y',y=-2),*[s for p,m in ((66,12),(100,18),(138,24)) for s in radial(9,8,'Y',p,m,0,-34,0)]),'外购简化')
    put('E04',ax,-290,az,ex=(-200,-620,0))
    defp('E05','驱动轴伸',ss,'shine','Ø28 × 92|与电机作为同一外购总成，单列供查图',pred,lambda:cy(28,92,'Y'),'外购简化')
    put('E05',ax,-12,az,ex=(-136,-242,0))
    defp('S03','电机法兰螺钉',ss,'al','M10 × 34，头径 16，高 10|内六角对边 8，螺纹简化',pred,lambda:polybolt(10,34,16,10,'Y',8),'标准件简化')
    for a in range(4):
        u=pi/4+a*pi/2
        put('S03',ax+78*cos(u),-40,az+78*sin(u),ex=(-145,107,0))
    defp('E06','砂带主动轮',alu,'al',f'外径 {n(da)}，轮宽 56，轴孔 Ø28|6 × Ø15 均布 Ø76，首孔沿 +X',pred,
        lambda:sub(ring(da,28,56,'Y'),*radial(15,60,'Y',76,6)))
    put('E06',ax,0,az,ex=(-160,65,0))
    defp('E07','主动轮端盖',ss,'gold','Ø48 × 10，内侧 Ø28 深 6|轴端紧固结构待定',pred,lambda:sub(cy(48,10,'Y'),cy(28,8,'Y',y=-3)))
    put('E07',ax,33,az,ex=(-150,205,0))
    defp('E08','接触轮芯',alu,'shine',f'Ø{n(db-34)} × 56，轴承孔 Ø52|6 × Ø22 均布 Ø100，首孔沿 +X',pred,
         lambda:sub(ring(db-34,52,56,'Y'),*radial(22,60,'Y',100,6)))
    put('E08',ex=(155,44,-35))
    defp('E09','接触轮胶圈',seal,'rubber',f'外径 {n(db)}，内径 {n(db-34)}，宽 56|36 条轴向槽，槽宽 3，径深 3',pred,
         lambda:sub(ring(db,db-34,56,'Y'),*[box(6,60,3,x=db/2).rotate((0,0,0),(0,1,0),a*10) for a in range(36)]),'易损件')
    put('E09',ex=(205,0,-111))
    defp('E10','接触轮轴承',buy,'steel','Ø52 / Ø25 × 15|轴承内部按整体表示，游隙未定',pred,lambda:ring(52,25,15,'Y'),'外购简化')
    for d in [-1,1]:put('E10',0,d*20.5,0,ex=(133,d*136,-18))
    defp('E11','接触轮内隔套',ss,'al','外径 36，孔 Ø25，长 26|夹在两只轴承内圈之间',pred,lambda:ring(36,25,26,'Y'))
    put('E11',ex=(114,74,57))
    defp('E12','接触轮阶梯轴',ss,'steel','从电机侧起，Ø46 × 8、Ø30 × 18|Ø36 × 12、Ø25 × 66|挡圈及螺纹简化',pred,lambda:join(cy(46,8,'Y',y=-62),cy(30,18,'Y',y=-49),cy(36,12,'Y',y=-34),cy(25,66,'Y',y=5)))
    put('E12',ex=(135,-334,0))
    defp('E13','接触轮挡环',ss,'gold','Ø38 / Ø25 × 10|端部止退连接待定',pred,lambda:ring(38,25,10,'Y'))
    put('E13',0,33,0,ex=(150,243,0))
    defp('E14','张紧轮',alu,'al',f'Ø{n(dc)} × 56，轴承孔 Ø42|中心距按砂带中线反算',pred,lambda:ring(dc,42,56,'Y'))
    put('E14',cx,0,cz,ex=(0,75,202))
    defp('E15','张紧轮轴承组',buy,'steel','Ø42 / Ø20 × 56|含内部间隔件，按整体外形表达',pred,lambda:ring(42,20,56,'Y'),'外购简化')
    put('E15',cx,0,cz,ex=(0,162,202))
    defp('E16','张紧轮轴',ss,'al','Ø20 × 148|靠板轴肩 Ø30 × 12',pred,
         lambda:join(cy(20,148,'Y',y=-42),cy(30,12,'Y',y=-34)))
    put('E16',cx,0,cz,ex=(0,-266,202))
    defp('E17','张紧滑座',str_m,'guard','52 × 58 × 48，孔 Ø20|孔中心沿侧板竖槽移动',pred,
        lambda:sub(box(52,58,48,r=4,edge='Y'),cy(20,62,'Y')))
    put('E17',cx,-87,cz,ex=(0,-271,121))
    defp('E18','张紧缸体',buy,'steel','缸筒 Ø42，长 134|底座 52 × 52 × 14，接口待定',pack,
        lambda:join(box(52,52,14,z=7,r=5),cy(42,134,z=81)),'外购简化')
    defp('E19','张紧活塞杆',buy,'shine',f'杆径 18，示意外露 {n(cz-24-88)}|配合张紧槽作竖向调节',pack,lambda:cy(18,cz-112),'外购简化')
    put('E18',cx,-84,-60,ex=(0,-302,-98))
    put('E19',cx,-84,(88+cz-24)/2,ex=(0,-311,20))
    defp('E20','环形砂带','磨料带','sand',f"带宽 {S['belt_width']}，中线周长 {S['belt_perimeter']}|厚 {n(K['thickness'])} 为拟定值，磨料与粒度待选|按三个外公切段及三段圆弧成形",spec,belt_shape,'易损件')
    put('E20',ex=(0,420,0))
    defp('E21','磨头观察侧罩','透明板','clear','板厚 6，3 × Ø29 让位孔|罩边为方案轮廓，接触区留口',pred,
        lambda:sub(poly_y(side,40,6),*[cy(29,12,'Y',x,43,z) for x,z in studs]),'自制参考',.4)
    put('E21',ex=(0,540,0))
    defp('E22','砂带围护罩',str_m,'guard','内宽 80，围板厚 6|工作侧开口，折弯工艺待定',pred,lambda:
        poly_y([(38,-116),(-426,-116),(-426,149),(-230,224),(-47,224),(38,100),
                (33,96),(-50,218),(-229,218),(-420,145),(-420,-110),(38,-110)],-40,80))
    put('E22',ex=(0,30,348))
def motor_y():
    # 凸缘安装电机外形，轴伸与风罩自成图号。
    b=join(cy(190,16,'Y',y=-8),cy(148,216,'Y',y=-124),
           cy(166,13,'Y',y=-222.5),cy(160,10,'Y',y=-34))
    fins=[box(12,161,4,x=78,y=-127).rotate((0,0,0),(0,1,0),k*15)
          for k in range(24) if k not in [16,17,18,19,20]]
    b=join(b,*fins,box(88,94,42,y=-120,z=83,r=6),box(95,101,7,y=-120,z=107.5,r=8))
    return sub(b,*radial(11,20,'Y',156,4,0,-8,0,pi/4))


def rotary():
    group('F','回转传动与承托')
    td=F['table_diameter']
    defp('F01','回转支承立座',str_m,'edge','柱 Ø60 × 144，两端 Ø90 × 12|高 168，上端中心盲孔 Ø13 深 28',pred,
        lambda:sub(join(cy(90,12,z=6),cy(60,144,z=84),cy(90,12,z=162)),cy(13,30,z=155)))
    for x in [-175,175]:
        for y in [-175,175]:put('F01',x,y,top,ex=(x*.65,y*.65,-120))
    defp('F02','回转减速箱',buy,'brt','箱体 246 × 222 × 154|输入轴沿 X，输出轴沿 Z|与 F03 配套，速比待定',pred,
        lambda:join(box(246,222,154,z=77,r=15),box(221,276,16,z=8,r=8),cy(162,12,z=160),cy(144,12,'X',117,0,87)),'外购简化')
    put('F02',0,0,top,ex=(0,-151,-126))
    def gearmotor():
        o=join(cy(144,16,'X',x=8),cy(123,205,'X',x=118.5),cy(139,52,'X',x=247),box(72,39,64,118,-67,0,r=6,edge='Y'))
        ribs=[box(177,9,4,x=116,y=65).rotate((0,0,0),(1,0,0),15*i) for i in range(24) if i not in [10,11,12,13,14]]
        return sub(join(o,*ribs),*radial(8,22,'X',103,16,x=272))
    defp('F03','回转驱动电机',buy,'cast',f"{n(S['rotary_motor_kW'])} kW，要求变频调速|法兰 Ø144，沿 X 伸出 273|2 至 10 m/min 的基准周长待定",spec,gearmotor,'外购简化')
    put('F03',123,0,337,ex=(215,-140,-130))
    defp('F04','回转支承座板',str_m,'blue','Ø600 × 20，中心孔 Ø128|4 × Ø13，方形孔距 350 × 350',pred,
        lambda:sub(ring(600,128,20),*[cy(13,22,'Z',x,y) for x in [-175,175] for y in [-175,175]]))
    put('F04',0,0,428,ex=(0,0,-42))
    defp('S04','支承座固定螺钉',ss,'steel','M12 × 45，头径 18，高 12|内六角对边 10，螺纹简化',pred,
         lambda:polybolt(12,45,18,12,'Z',10),'标准件简化')
    for x in (-175,175):
        for y in (-175,175):put('S04',x,y,438,ex=(x*.44,y*.44,100))
    defp('F05','回转支承外圈',buy,'cast','Ø458 / Ø392 × 36|滚动体、密封与内滚道简化',pred,lambda:ring(458,392,36),'外购简化')
    put('F05',0,0,456,ex=(0,0,60))
    group('F2','回转台与可换托板',angle=idx)
    kin('turn')
    defp('F06','回转支承内圈',buy,'steel','Ø392 / Ø340 × 36|与外圈配套，配合间隙省略',pred,lambda:ring(392,340,36),'外购简化')
    put('F06',0,0,456,ex=(0,0,120))
    defp('F07','回转传动法兰',ss,'al','轴套 Ø100 × 42，凸缘 Ø164 × 16|6 × Ø12，孔距圆 Ø134',pred,
        lambda:sub(join(cy(100,42,z=21),cy(164,16,z=50)),*radial(12,18,'Z',134,6,z=50)))
    put('F07',0,0,416,ex=(0,0,20))
    def disk():
        holes=[cq.Workplane('XY',origin=(0,0,-16)).center(310,0).slot2D(72,16).extrude(32).val().rotate((0,0,0),(0,0,1),k*45) for k in range(8)]
        return sub(cy(td,26),*holes,*radial(13,28,'Z',490,8),*radial(12,29,'Z',134,6))
    defp('F08','回转工作盘',str_m,'steel',f'Ø{n(td)} × 26，8 槽 72 × 16，槽心半径 310|8 × Ø13 均布 Ø490|6 × Ø12 均布 Ø134，均自 +X 起',pred,disk)
    put('F08',0,0,487,ex=(0,0,216))
    defp('F09','托板增高环',str_m,'blue','筒壁 Ø440 / Ø416，两端法兰 Ø520|总高 110，法兰厚 14|两端各 8 × Ø13，孔距圆 Ø490',pred,
         lambda:sub(join(ring(520,416,14,z=7),ring(440,416,82,z=55),ring(520,416,14,z=103)),*radial(13,116,'Z',490,8,z=55)))
    put('F09',0,0,500,ex=(0,0,352))
    defp('F10','可换工件托板',str_m,'al','560 × 560 × 30，R25|8 × Ø13 均布 Ø490，首孔沿 +X|实际夹具依工件槽底改型',pack,
        lambda:sub(box(560,560,30,r=25),*radial(13,32,'Z',490,8)))
    put('F10',0,0,625,ex=(0,0,514))
    defp('F11','下承托软垫',seal,'rubber','560 × 560 × 10，R25|材料、硬度及固定方式待核',pack,lambda:box(560,560,10,r=25),'易损件')
    put('F11',0,0,645,ex=(0,0,598))
    defp('F12','回转盘外缘下罩',str_m,'blue','外径 746，厚 3，高 46|罩顶与回转盘下端面留 6 间隔',pred,
         lambda:ring(746,740,46))
    group('F3','回转盘下护罩')
    kin('fixed')
    put('F12',0,0,445,ex=(0,0,85))
    defp('F13','环罩连接板',str_m,'blue','外径 746 / 内径 600，厚 4|外环托板，与座板连接工艺待定',pred,lambda:ring(746,600,4))
    put('F13',0,0,420,ex=(0,0,-99))
def press():
    group('G','顶压横梁与液压缸')
    assert 1810<=sup<=1900 and Z==2370
    # 基准面为工件上缘，顶压板随回转件转动，缸体、活塞杆保持静止。
    defp('G01','顶压承载横梁',tube_m,'blue',f'截面 240 × 190，壁厚 12，长 {n(Y*2)}|杆孔 Ø94，4 × Ø14 均布 Ø184|首孔偏 +X 轴 45°',pred,
         lambda:sub(tube(240,2*Y,190,'Y',12,14),cy(94,200),*radial(14,200,'Z',184,4,phi=pi/4)))
    put('G01',0,0,Z-95,ex=(0,0,310))
    defp('G02','法兰液压缸',buy,'steel','法兰 Ø220 × 20，筒 Ø130 × 230|4 × Ø14，孔距圆 Ø184，起角 45°|压力、行程、密封及内部结构待定',pack,
        lambda:sub(join(cy(220,20,z=10),cy(130,230,z=135),cy(154,18,z=259)),*radial(14,24,'Z',184,4,z=10,phi=pi/4)),'外购简化')
    put('G02',0,0,Z,ex=(0,0,568))
    defp('G03','液压缸外露杆',buy,'shine',f'Ø56，图示露长 {n(Z-sup-152)}|按缸外连接段表示，未定液压行程',pack,lambda:cy(56,Z-sup-152),'外购简化')
    put('G03',0,0,(Z+sup+152)/2,ex=(0,0,203))
    defp('G04','顶压轴承座',str_m,'edge','底座 Ø176 × 30，顶部 Ø108 × 22|轴承保持结构简化',pred,lambda:join(cy(176,30,z=15),cy(108,22,z=41)))
    put('G04',0,0,sup+100,ex=(0,0,90))
    defp('G05','随转推力轴承',buy,'steel','外径 152，孔 Ø76，厚 24|按一个外购单元表示',pred,lambda:ring(152,76,24),'外购简化')
    put('G05',0,0,sup+88,ex=(0,0,0))
    group('G2','上压盘随转件',angle=idx)
    kin('turn')
    defp('G06','上压盘连接座',ss,'al','法兰 Ø236 × 16，台阶 Ø162 × 20|8 × Ø11 均布 Ø202，起角 0°',pred,
        lambda:sub(join(cy(236,16,z=8),cy(162,20,z=26)),*radial(11,18,'Z',202,8,z=8)))
    put('G06',0,0,sup+40,ex=(0,0,-124))
    a=F['platen']
    defp('G07','可换上压板',alu,'al',f'{a} × {a} × 30，四角 R22|8 × Ø11 均布 Ø202，首孔沿 +X|边缘贴合范围依槽口定制',pack,
        lambda:sub(box(a,a,30,r=22),*radial(11,32,'Z',202,8)))
    defp('G08','上压柔性垫',seal,'rubber',f'{a} × {a} × 10，R22|压持面积、防变形能力待验证',pack,lambda:box(a,a,10,r=22),'易损件')
    put('G07',0,0,sup+25,ex=(0,0,-248))
    put('G08',0,0,sup+5,ex=(0,0,-338))


def utility():
    group('H','液压动力与气源接口',(1010,315,250))
    defp('H01','液压油箱体',str_m,'blue','384 × 520 × 308，壁厚 5|上口敞开，角 R12，接口暂略',pack,
        lambda:sub(box(384,520,308,z=154,r=12),box(374,510,306,z=158,r=7)))
    defp('H02','油箱盖板',str_m,'al','400 × 532 × 12，R10|管口及安装孔按液压原理图另定',pack,lambda:box(400,532,12,r=10))
    defp('H03','油箱底脚',tube_m,'edge','长 380，截面 48 × 48|方管壁厚 4，外角 R5',pred,lambda:tube(380,48,48,'X',4,5))
    for d in [-1,1]:put('H03',0,194*d,24,ex=(0,d*115,-142))
    put('H01',0,0,48,ex=(0,0,-68));put('H02',0,0,362,ex=(0,0,78))
    defp('H04','液压泵电机组',buy,'cast','下法兰 Ø200，电机外径 152|泵壳及内部传动按外形合并|流量、压力和电机参数待选',pack,
        lambda:join(cy(200,16,z=8),cy(115,90,z=61),cy(176,13,z=112.5),cy(152,168,z=203),
        cy(163,46,z=310),box(74,60,76,y=81,z=206,r=5,edge='Y'),*[box(13,5,144,x=80,z=202).rotate((0,0,0),(0,0,1),a*20) for a in range(18) if a not in (3,4,5,6)]),'外购简化')
    put('H04',-48,90,368,ex=(-150,132,228))
    defp('H05','回油过滤器',buy,'steel','Ø74 × 148，端盖 Ø88 × 15|过滤等级及旁通配置待定',pack,
        lambda:join(cy(74,148,z=74),cy(88,15,z=155.5)),'外购简化')
    put('H05',128,154,368,ex=(150,110,179))
    defp('H06','阀块',buy,'al','280 × 90 × 76，角 R5|3 个上接口 Ø18，节距 86，深 20',pack,
        lambda:sub(box(280,90,76,r=5),*[cy(18,24,z=30,x=x) for x in [-86,0,86]]),'外购简化')
    put('H06',0,-145,406,ex=(0,-175,125))
    defp('H07','电磁阀单元',buy,'dark','70 × 66 × 42，双端线圈 Ø36|总长 158，接口仅示意',pack,
        lambda:join(box(70,66,42,r=3),cy(36,158,'Y'),box(40,44,26,z=34,r=4)),'外购简化')
    for x in [-86,0,86]:put('H07',x,-145,465,ex=(x*.9,-165,245))
    defp('H08','加油空气滤帽',buy,'orange','座 Ø48，高 42，盖 Ø64 × 36|滤芯与螺纹省略',pack,
        lambda:join(cy(48,42,z=21),cy(64,36,z=60)),'外购简化')
    put('H08',124,-18,368,ex=(166,-40,165))
    defp('H09','气源处理单元',buy,'al','连接板 18 × 188 × 126|双杯 Ø54，接口与调压范围待定',pack,
        lambda:join(box(18,188,126,x=9,r=6,edge='X'),box(86,168,54,x=61,z=21,r=5),
                    *[cy(54,116,'Z',65,a,-64) for a in (-43,43)],cy(46,54,'Z',65,-43,75)),'外购简化')
    put('H09',-278,115,1060,ex=(286,146,0))
def electric():
    group('J','控制柜与电气接口',(1010,0,250))
    def shell():
        return sub(box(460,478,1770,r=6,edge='Y'),box(452,476,1762,y=-2,r=3,edge='Y'),
                   *[cy(30,12,'Y',x,238,-797) for x in (-144,-72,0,72,144)])
    defp('J01','控制柜箱体','喷塑钢板','shell','460 × 478 × 1770，侧壁 4，背壁 3|5 × Ø30 背部进线，孔距 72|指定 RAL7035，防护目标 IP54',spec,shell)
    put('J01',0,-480,945,ex=(0,195,0))
    defp('J02','控制柜底座',str_m,'edge','460 × 478 × 60，立壁 6|圆角 R8，内腔贯通',pred,
        lambda:tube(460,478,60,'Z',6,8))
    put('J02',0,-480,30,ex=(0,0,-124))
    defp('J03','电缆密封接头',buy,'rubber','孔 Ø18，夹持外径 30|双侧挡边 Ø42，夹持槽宽 4',spec,
        lambda:join(ring(42,18,10,'Y',y=7),ring(30,18,4,'Y'),ring(42,18,10,'Y',y=-7)),'外购简化')
    for x in [-144,-72,0,72,144]:put('J03',x,-243,148,ex=(.8*x,261,-110))
    defp('J04','内装元件安装板',str_m,'al','404 × 7 × 1410|可装区域示意，孔位待电气清单',pred,
        lambda:box(404,7,1410,r=7,edge='Y'))
    put('J04',0,-247.5,993,ex=(0,-104,0))
    defp('J05','电器安装轨',buy,'steel','长 360，截面高 35，厚 12|帽形细节按包络简化',pred,lambda:box(360,12,35),'外购简化')
    for h in (510,929,1370):put('J05',0,-257,h,ex=(0,-188,0))
    defp('J06','变频器外形',buy,'cast','140 × 165 × 240|两套功率档与型号待选|本图仅示安装空间',pack,
        lambda:join(box(140,155,240,y=-77.5,r=7,edge='Y'),box(94,10,66,y=-160,z=51,r=4,edge='Y')),'外购简化')
    for d in (-1,1):put('J06',d*89,-263,1370,ex=(d*100,-320,140))
    defp('J07','控制器与端子组',buy,'dark','320 × 90 × 118|端子、PLC 及保护元件待选型',pack,
        lambda:box(320,90,118,r=5,edge='Y'),'外购简化')
    put('J07',0,-308,929,ex=(0,-335,0))
    defp('J08','直流电源模块',buy,'steel','DC 24 V，模块宽 160|外形 160 × 110 × 142，功率待定',spec,lambda:box(160,110,142,r=5,edge='Y'),'外购简化')
    put('J08',-84,-318,510,ex=(-88,-328,-64))
    defp('J09','保护接地铜排','铜材','gold','长 150，宽 36，厚 8|6 × Ø7，节距 23，首孔边距 17.5',spec,
        lambda:sub(box(150,8,36,r=3,edge='Y'),*[cy(7,12,'Y',x*23) for x in np.arange(-2.5,3,1)]))
    put('J09',90,-267,510,ex=(84,-269,-102))
    defp('J10','柜门','喷塑钢板','shell','460 × 1770 × 12，角 R5|开窗 300 × 174，风口 220 方|门锁与器件孔位见三视图',spec,
        lambda:sub(box(460,12,1770,r=5,edge='Y'),box(300,18,174,z=430,r=6,edge='Y'),box(220,18,220,z=-544),
            *[cy(22,18,'Y',x,0,174) for x in (-132,-52,47,132)],*[cy(24,18,'Y',188,0,k) for k in (-306,625)]))
    put('J10',0,-725,945,ex=(0,-515,0))
    defp('J11','带锁柜门转舌',buy,'dark','锁孔 Ø24，外头 Ø32 × 8|专用钥匙机构简化',spec,lambda:join(cy(24,32,'Y',y=16),cy(32,8,'Y',y=-4)),'外购简化')
    for z in (639,1570):put('J11',188,-731,z,ex=(65,-663,0))
    defp('J12','过滤通风组件',buy,'face','法兰 246 方，内嵌 216 方|百叶槽 12 × 198 × 8，间隔 8|过滤、散热和防护等级待验证',spec,
        lambda:sub(join(box(246,22,246,y=-11,r=8,edge='Y'),box(216,88,216,y=44,r=7,edge='Y')),
            *[box(198,28,8,y=-12,z=(k-5.5)*16,r=2,edge='Y') for k in range(12)]),'外购简化')
    put('J12',0,-731,401,ex=(0,-772,-72))
    group('J2','操作面板与报警',(1010,-731,250))
    defp('J13','人机界面外框',buy,'dark','外框 334 × 208，厚 20|嵌入体 298 × 172，进深 54|可视窗口 286 × 160',spec,
        lambda:sub(join(box(334,20,208,y=-10,r=10,edge='Y'),box(298,54,172,y=27,r=7,edge='Y')),box(286,8,160,y=-19,r=5,edge='Y')),'外购简化')
    put('J13',0,0,1375,ex=(0,-705,65))
    defp('J14','人机界面显示面','显示模块','display','286 × 160，厚 5，R5|与外框合并选型，界面内容未定义',pack,lambda:box(286,5,160,r=5,edge='Y'),'外购简化')
    put('J14',0,-17.5,1375,ex=(0,-813,65))
    defp('J15','按钮安装座',buy,'dark','安装孔 Ø22，座外径 36|伸出 10，柜内段 38',pred,
        lambda:join(cy(36,10,'Y',y=-5),cy(22,38,'Y',y=19)),'外购简化')
    for x in (-132,-52,47,132):put('J15',x,0,1119,ex=(x*.4,-625,0))
    for i,u,col,x in [('J16','启动按钮帽','green',-132),('J17','停止按钮帽','red',-52),('J18','复位按钮帽','cyan',47)]:
        defp(i,u,buy,col,'Ø27 × 9|标识与控制逻辑待定',pred,lambda:cy(27,9,'Y'),'外购简化')
        put(i,x,-14.5,1119,ex=(x*.4,-715,0))
    defp('J19','急停黄色衬盘',buy,'guard','外径 70，厚 5|与蘑菇头配套表示',spec,lambda:cy(70,5,'Y'),'外购简化')
    put('J19',132,-12.5,1119,ex=(55,-710,0))
    defp('J20','急停蘑菇头',buy,'red','头 Ø48 × 24，颈 Ø26 × 16|安装接口示意，复位与回路待确认',spec,
        lambda:join(cy(26,16,'Y',y=-8),cy(48,24,'Y',y=-28)),'外购简化')
    put('J20',132,-15,1119,ex=(55,-796,0))
    defp('J21','声光报警灯座',buy,'dark','底座 Ø92 × 16，支柱 Ø28 × 142|上端接口 Ø70 × 14',spec,lambda:join(cy(92,16,z=8),cy(28,142,z=87),cy(70,14,z=165)),'外购简化')
    put('J21',0,261,1830,ex=(0,0,183))
    for z,i,title,col in [(2032,'J22','运行指示灯段','green'),(2092,'J23','待机指示灯段','guard'),(2152,'J24','报警指示灯段','red')]:
        defp(i,title,buy,col,'Ø68 × 60，按三色灯体分段表示|颜色逻辑待确认',pred,lambda:cy(68,60),'外购简化')
        put(i,0,261,z,ex=(0,0,255+z-2032))
    defp('J25','报警蜂鸣器',buy,'dark','Ø72 × 34|声压、报警条件与回路待确认',spec,lambda:cy(72,34),'外购简化')
    put('J25',0,261,2199,ex=(0,0,470))


def guard():
    group('K','防护框架与集尘接口')
    xl=X0+30; xr=730; span=xr-xl-60; mid=(xr+xl)*.5; ht=Z-top; dep=2*Y-120
    defp('K01','防护立柱',tube_m,'blue',f'60 × 60 × 4，净高 {n(ht)}|外角 R5，上接护框',pred,lambda:tube(60,60,ht,'Z',4))
    for x in (xl,xr):
        for d in (-1,1):put('K01',x,(Y-30)*d,top+ht/2,ex=(-205 if x<0 else 205,220*d,0))
    defp('K02','防护顶框横梁',tube_m,'blue',f'60 × 60 × 4，长 {n(span+120)}|跨接立柱与顶压承载横梁',pred,
        lambda:tube(span+120,60,60,'X',4))
    for d in (-1,1):put('K02',mid,d*(Y-30),Z+30,ex=(0,d*195,236))
    defp('K03','防护顶框侧梁',tube_m,'blue',f'60 × 60 × 4，净长 {n(dep)}|连接前后顶框横梁',pred,lambda:tube(60,dep,60,'Y',4))
    for x in [xl,xr]:put('K03',x,0,Z+30,ex=(-200 if x<0 else 200,0,239))
    defp('K04','侧面封板','喷塑钢板','shell',f'厚 4，宽 {n(dep)}，高 {n(ht)}|两侧对称安装，开孔待现场配套',pred,lambda:box(4,dep,ht))
    for x in [xl,xr]:put('K04',x,0,top+ht/2,ex=(-327 if x<0 else 324,0,0))
    # 后板在承载横梁下留出避让口。
    defp('K05','后部封板','喷塑钢板','face',f'宽 {n(span)}，高 {n(ht)}，厚 4|上边开 240 × 190 缺口|集尘孔 Ø150，距左缘 {n(-600-xl-30)}',pred,
        lambda:sub(box(span,4,ht,x=mid,z=top+ht/2),box(240,10,192,x=0,z=Z-94),cy(150,10,'Y',-600,0,1200)))
    put('K05',0,Y-30,0,ex=(0,390,0))
    defp('K06','集尘法兰接管',str_m,'steel','管径 Ø158 / Ø150，接管长 125|法兰 Ø220 × 10，6 × Ø11 均布 Ø192|风量与除尘工艺待定',pack,
        lambda:sub(join(ring(220,150,10,'Y',y=5),ring(158,150,125,'Y',y=72.5)),*radial(11,14,'Y',192,6,y=5)))
    put('K06',-600,Y-28,1200,ex=(0,605,0))
    defp('K07','防护顶板','喷塑钢板','shell',f'板厚 4，长 {n(span)}，宽 {n(dep)}|顶压缸让位孔 Ø250，孔心在回转轴',pred,
        lambda:sub(box(span,dep,4,x=mid),cy(250,6)))
    put('K07',0,0,Z+2,ex=(0,0,400))
    defp('K08','侧腔检修盖','喷塑钢板','shell','宽 490，深 760，高 740|板厚 3，底部及内侧敞开|端部接口按动力单元实物调整',pred,
        lambda:sub(box(490,760,740,r=7),box(490,754,740,x=-3,z=-3,r=4)))
    put('K08',1005,325,620,ex=(453,145,0))
    # 前门透明板、内锁和门把手可在交互模型中整组隐藏。
    group('K2','双开观察门与互锁')
    dw=(xr-xl-8)/2; dh=ht-24; center=top+ht/2
    defp('K09','前门框',str_m,'edge',f'外框 {n(dw)} × {n(dh)}，厚 32|边宽 36，外 R12，内 R9',pred,
        lambda:sub(box(dw,32,dh,r=12,edge='Y'),box(dw-72,38,dh-72,r=9,edge='Y')))
    defp('K10','前门观察板','透明板','clear',f'{n(dw-72)} × {n(dh-72)}，厚 8|四角 R9，材质与抗冲击能力待核',pack,lambda:box(dw-72,8,dh-72,r=9,edge='Y'),'自制参考',.14)
    defp('K11','左门铰链',buy,'steel','总高 120，轴筒 Ø28|两侧安装页板按一个总成表示',pred,
        lambda:join(cy(28,120),box(44,12,92,x=20,y=9,r=4,edge='Y'),box(12,48,92,x=-9,y=23,r=4,edge='X')),'外购简化')
    defp('K14','右门铰链',buy,'steel','总高 120，轴筒 Ø28|按 K11 左右对称处理',pred,
        lambda:join(cy(28,120),box(44,12,92,x=-20,y=9,r=4,edge='Y'),box(12,48,92,x=9,y=23,r=4,edge='X')),'外购简化')
    defp('K12','前门拉手',buy,'dark','握持杆 Ø23，长 266|安装柱 Ø24，中心距 226，伸出 70',pred,
         lambda:join(cy(23,266,'Z',y=-70),cy(24,70,'Y',y=-35,z=-113),cy(24,70,'Y',y=-35,z=113)),'外购简化')
    defp('K13','门联锁装置',buy,'guard','安装包络 88 × 34 × 92，R7|传感与锁止型式待安全设计',pack,lambda:box(88,34,92,r=7,edge='Y'),'外购简化')
    for d in (-1,1):
        x=mid+d*(dw/2+4)
        put('K09',x,-Y-16,center,ex=(d*261,-385,0))
        put('K10',x,-Y-16,center,ex=(d*261,-536,0))
        put('K12',mid+d*22,-Y-32,center,ex=(d*261,-645,0))
        for dz in [-810,0,810]:
            put('K11' if d<0 else 'K14',mid+d*(dw+18),-Y-47,center+dz,rz=0,ex=(d*452,-298,0))
    put('K13',mid,-Y-49,Z-100,ex=(0,-646,110))
def build():
    if parts:return
    for fn in (frame,feed_y,feed_z,feed_x,grinding,rotary,press,utility,electric,guard):
        fn()
    assert set(parts)==set(count)
    for i,p in parts.items():
        p['qty']=count[i]
        p['groups']=list(dict.fromkeys(a['group'] for a in inst if a['part']==i))
        assert p['solids']==1 and p['volume']>0, i
    for g,info in groups.items():
        info['qty']=len([a for a in inst if a['group']==g])
    print('BTG-01',len(parts),'part numbers,',len(inst),'instances,',len(groups),'groups',flush=True)


def linear(rgb):
    return [(v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4) for v in rgb]
def rgb(p):
    return [int(p['color'][k:k+2],16)/255 for k in (1,3,5)]
def located(a):
    return cq.Location(cq.Vector(*a['p']),cq.Vector(0,0,1),a['rz'])
def step_export(base_dir):
    # 使用 ASCII 相对文件名，兼容部分 Windows OCCT 版本。
    from cadquery.occ_impl.exporters.assembly import exportAssembly
    cwd=Path.cwd(); os.chdir(base_dir)
    try:
        ac=cq.Assembly(name='BTG01'); acs={g:cq.Assembly(name='BTG01-'+g) for g in groups}
        for a in inst:
            i=a['part']; p=parts[i]
            acs[a['group']].add(sh[i],name=a['uid'],loc=located(a),color=cq.Color(*rgb(p),p['alpha']))
        for g,m in acs.items():
            ac.add(m)
            assert exportAssembly(m,'01_CAD/Assemblies/BTG01-'+g+'.step')
        assert exportAssembly(ac,'01_CAD/BTG01.step')
        for i in sorted(parts):
            p=parts[i]
            a=cq.Assembly(name=i+'_local')
            a.add(sh[i],name=i,color=cq.Color(*rgb(p),p['alpha']))
            assert exportAssembly(a,'02_Parts/'+i+'.step')
        print('STEP export complete',flush=True)
    finally:os.chdir(cwd)
def triangulate(i):
    # 以拓扑面为界计算法向，保留棱边，不对不同平面盲目平滑。
    # 回转大圆使用更细的角度步长，小圆尽量保持象限端点。
    div=200 if i in ('F04','F05','F06','F08','F09','F12','F13') else (160 if i in ('E20','G02','G06','K06','E03','H04') else 100)
    v,f=sh[i].tessellate(.045,4*pi/(div-.15))
    pts=np.asarray([(u.x,u.y,u.z) for u in v],dtype=np.float64)
    tr=np.array(f,dtype=np.int64)
    pp=pts[tr]
    area=np.cross(pp[:,1]-pp[:,0],pp[:,2]-pp[:,0])
    keep=np.linalg.norm(area,axis=1)>1e-9
    tr=tr[keep]; area=area[keep]
    ids,idx=np.unique(tr.reshape(-1),return_inverse=True)
    tr=idx.reshape(-1,3); pts=pts[ids]
    norm=np.zeros_like(pts)
    for j in (0,1,2):np.add.at(norm,tr[:,j],area)
    nn=np.linalg.norm(norm,axis=1);norm[nn<1e-10]=[0,0,1]
    norm/=np.linalg.norm(norm,axis=1)[:,None]
    return pts.astype('<f4'),norm.astype('<f4'),tr.astype('<u4')
def glb_export(target):
    # 采用 glTF 的米制和 Y 向上，X、Y、Z 转换为 X、Z、-Y。
    data=bytearray()
    doc={'asset':{'version':'2.0','generator':'BTG-01 / CAD geometry'},'scene':0,'scenes':[{'nodes':[0]}],
         'nodes':[{'name':'BTG01','children':[]}],'meshes':[],'materials':[],'buffers':[],'bufferViews':[],'accessors':[]}
    ix={};ig={}
    def acc(data_array,elem,ty,typ):
        ar=data_array.tobytes()
        vw=len(doc['bufferViews'])
        doc['bufferViews'].append({'buffer':0,'byteOffset':len(data),'byteLength':len(ar),'target':ty})
        data.extend(ar)
        ac={'bufferView':vw,'componentType':elem,'type':typ,'count':len(data_array)}
        if typ=='VEC3':
            ac['min']=data_array.min(0).tolist();ac['max']=data_array.max(0).tolist()
        doc['accessors'].append(ac)
        return len(doc['accessors'])-1
    for i in sorted(parts):
        p=parts[i];v,normal,tri=triangulate(i); p['triangles']=len(tri)
        def yup(u):return np.stack((u[:,0],u[:,2],-u[:,1]),axis=1).astype('<f4')
        pos=acc(yup(v*.001),5126,34962,'VEC3')
        nr=acc(yup(normal),5126,34962,'VEC3')
        ind=acc(tri.flatten(),5125,34963,'SCALAR')
        ix[i]=k=len(doc['meshes'])
        col=linear(rgb(p))
        metal=.56 if p['color'] in (colors[c] for c in ('al','steel','gold','shine')) else .12
        mat={'name':i,'pbrMetallicRoughness':{'baseColorFactor':col+[p['alpha']],'metallicFactor':metal,'roughnessFactor':.38 if metal>.3 else .55}}
        if p['alpha']<1:mat.update(doubleSided=True,alphaMode='BLEND')
        doc['materials'].append(mat)
        doc['meshes'].append({'name':i,'primitives':[{'attributes':{'POSITION':pos,'NORMAL':nr},'indices':ind,'material':k}]})
    for g in groups:
        ig[g]=len(doc['nodes']);doc['nodes'][0]['children'].append(ig[g])
        doc['nodes'].append({'name':g+' '+groups[g]['name'],'children':[]})
    for a in inst:
        u,v,w=a['p'];q=radians(a['rz'])/2
        doc['nodes'][ig[a['group']]]['children'].append(len(doc['nodes']))
        doc['nodes'].append({'name':a['uid'],'mesh':ix[a['part']],
            'translation':[u*.001,w*.001,-v*.001],'rotation':[0,sin(q),0,cos(q)],
            'extras':{'group':a['group'],'part':a['part'],'title':parts[a['part']]['name']}})
    doc['buffers']=[{'byteLength':len(data)}]
    js=json.dumps(doc,ensure_ascii=False,separators=(',',':')).encode('utf8'); js+=b' '*((-len(js))%4)
    with open(target,'wb') as fp:
        fp.write(struct.pack('<4sII',b'glTF',2,28+len(js)+len(data)))
        fp.write(struct.pack('<I4s',len(js),b'JSON'));fp.write(js)
        fp.write(struct.pack('<I4s',len(data),b'BIN\x00'));fp.write(data)
    print('GLB bytes',target.stat().st_size,'triangles',sum(p['triangles']*p['qty'] for p in parts.values()),flush=True)
def manifest(out):
    payload={'parameters':PARAM,'groups':groups,'parts':{i:parts[i] for i in sorted(parts)},'instances':inst,'belt':path_info}
    (out/'01_CAD'/'model.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False),encoding='utf8')
    with (out/'01_CAD'/'placement.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp);w.writerow(['实例','图号','零件名称','组件','组件名称','中心 X / mm','中心 Y / mm','中心 Z / mm','绕 Z 角度 / deg','运动组'])
        for a in inst:w.writerow([a['uid'],a['part'],parts[a['part']]['name'],a['group'],groups[a['group']]['name'],*a['p'],a['rz'],a['motion']])
def export(out):
    out=Path(out).resolve()
    if out.exists() and any(out.iterdir()):raise FileExistsError('为保留既有文件，输出目录必须为空')
    (out/'01_CAD'/'Assemblies').mkdir(exist_ok=True,parents=True)
    (out/'02_Parts').mkdir(exist_ok=True)
    build();step_export(out);glb_export(out/'01_CAD'/'BTG01.glb');manifest(out)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description='BTG-01 参数化装配导出')
    parser.add_argument('--out',type=Path,required=True,help='输出到新的空目录')
    args=parser.parse_args()
    export(args.out)

