# -*- coding: utf-8 -*-
from meshio_btg import *
from pathlib import Path
import json,math,sys,re
import ezdxf
from ezdxf import zoom,units
from ezdxf.enums import TextEntityAlignment as Align
from collections import defaultdict,Counter
def fmt(x):return ('%.3f'%x).rstrip('0').rstrip('.')
def circles(elems):
    d=defaultdict(lambda:defaultdict(list))
    for e in elems:
        if e[0]=='C':d[round(e[3],5)][(round(e[1],5),round(e[2],5))]=[e[1],e[2]]
    return d
def axis_markers(arr,rmin=0):
    cc=circles(arr);out=[];radial=[]
    for r,pts in sorted(cc.items(),reverse=True):
        if r<rmin:continue
        for p in pts:
            if any(math.hypot(p[0]-x,p[1]-y)<.01 for x,y,t in out):continue
            out.append((*p,r))
        if len(pts)>=3:
            c=np.mean(list(pts),axis=0);v=np.asarray(list(pts))-c
            rs=np.linalg.norm(v,axis=1)
            theta=np.sort(np.arctan2(v[:,1],v[:,0]))
            diff=np.diff([*theta,theta[0]+math.pi*2])
            if max(rs)-min(rs)<.01 and np.ptp(diff)<.002 and rs[0]>r*1.8:
                radial.append((*c,rs[0],r,len(pts)))
    return out,radial
def draw(file,label,size,title,paths,material,detail,qty,full=False):
    doc=ezdxf.new('R2013',setup=True,units=units.MM)
    doc.header['$MEASUREMENT']=1;doc.header['$INSUNITS']=units.MM
    m=doc.modelspace()
    doc.styles.add('CN',font='msyh.ttc')
    for name,color,lt,lw in [('VISIBLE',7,'Continuous',35),('HIDDEN',8,'DASHED',15),('CENTERLINE',3,'CENTER',13),
                       ('DIMENSION',4,'Continuous',18),('ANNOTATION',7,'Continuous',20),('AXONOMETRIC',5,'Continuous',20),
                       ('FRAME',8,'Continuous',20),('REFERENCE',2,'DASHED',18)]:
        doc.layers.add(name,color=color,linetype=lt,lineweight=lw)
    X,Y,Z=size;D=max(size); t=D/64;gap=t*14
    doc.header['$LTSCALE']=t*.22
    def draw_line(p,q,la):
        m.add_line(p,q,dxfattribs={'layer':la})
    def txt(p,s,h,alig=Align.MIDDLE_LEFT,la='ANNOTATION'):
        m.add_text(s,height=h,dxfattribs={'style':'CN','layer':la}).set_placement(p,align=alig)
    def dim(p,q,bas,vert=False):
        dim=m.add_linear_dim(base=bas,p1=p,p2=q,angle=90 if vert else 0,dimstyle='EZDXF',
          override={'dimscale':1.,'dimlfac':1.,'dimtxt':t*.98,'dimdec':3,'dimzin':8,'dimasz':.8*t,'dimgap':.34*t,'dimexe':.55*t,'dimexo':.28*t,'dimtad':1,'dimdsep':46,'dimclrd':4,'dimclre':4,'dimclrt':4},
          dxfattribs={'layer':'DIMENSION'})
        dim.render()
    def paint(paths,c,shift=(0,0),iso=False):
        ox=c[0]-shift[0];oy=c[1]-shift[1]
        for field,lay in [('h','HIDDEN'),('v','AXONOMETRIC' if iso else 'VISIBLE')]:
            if full and field=='h':continue
            dd={'layer':lay}
            for e in paths[field]:
                if e[0]=='L':draw_line((ox+e[1],oy+e[2]),(ox+e[3],oy+e[4]),lay)
                if e[0]=='C':m.add_circle((ox+e[1],oy+e[2]),e[3],dxfattribs=dd)
                if e[0]=='A':m.add_arc((ox+e[1],oy+e[2]),e[3],e[4],e[5],dxfattribs=dd)
                if e[0]=='P' and len(e)>2:m.add_lwpolyline([(ox+x,oy+y) for x,y in e[1:]],dxfattribs=dd)
        if not iso and not full:
            centers,rings=axis_markers(paths['v'],.36*t)
            for x,y,r in centers:
                margin=min(t*.65,.4*r)
                draw_line((ox+x-r-margin,oy+y),(ox+x+r+margin,oy+y),'CENTERLINE')
                draw_line((ox+x,oy+y-r-margin),(ox+x,oy+y+r+margin),'CENTERLINE')
            for x,y,r,rr,nn in rings:m.add_circle((ox+x,oy+y),r,dxfattribs={'layer':'CENTERLINE'})
    cx=(X+Y)/2+gap; cy=-(Z+Y)/2-gap
    off={'front':(-160,1319),'left':(3.25,1319),'top':(-160,-3.25)}
    for view,c in [('front',(0,0)),('left',(cx,0)),('top',(0,cy))]:
        paint(paths[view],c,off[view] if full else (0,0))
    for x,y,title_ in [(0,-Z/2-2.65*t,'主视图   XZ'),(cx,-Z/2-2.65*t,'左视图   YZ'),(0,cy-Y/2-2.65*t,'俯视图   XY')]:
        txt((x,y),title_,t,Align.MIDDLE_CENTER)
    dim((-X/2,Z/2),(X/2,Z/2),(0,Z/2+3*t))
    dim((-X/2,-Z/2),(-X/2,Z/2),(-X/2-3.35*t,0),True)
    dim((cx-Y/2,Z/2),(cx+Y/2,Z/2),(cx,Z/2+3*t))
    dim((-X/2,cy-Y/2),(-X/2,cy+Y/2),(-X/2-3.35*t,cy),True)
    left=-X/2-9*t; bottom=cy-Y/2-7.5*t;right=cx+Y/2+6*t;top=Z/2+9*t
    if full:
        ox=160;fy=-1319
        draw_line((ox,fy-1.2*t),(ox,fy+Z+1.25*t),'CENTERLINE')
        for xl,xr,low,high in [(-300,300,650,1850)]:
            m.add_lwpolyline([(ox+xl,fy+low),(ox+xr,fy+low),(ox+xr,fy+high),(ox+xl,fy+high)],close=True,dxfattribs={'layer':'REFERENCE'})
        dim((ox+300,fy+650),(ox+300,fy+1850),(ox+496,fy+650),True)
        dim((ox-300,fy+650),(ox+300,fy+650),(ox,fy+517))
        dim((ox+300,fy),(ox+300,fy+650),(ox+496,fy),True)
    else:
        # 附加轴测图保持投影比例，不作量取依据。
        uv=GEO[label][0]@cam((1,-1,1))[:2].T
        lo,hi=uv.min(axis=0),uv.max(axis=0);mid=(lo+hi)*.5
        W=max(hi[0]-lo[0]+9*t,44*t);h=hi[1]-lo[1]
        top=max(top,bottom+h+29*t)
        paint(paths['iso'],(right+W*.5,top-6*t-h*.5),mid,True)
        txt((right+W*.5,top-3*t),'轴测图   ISO',t,Align.MIDDLE_CENTER)
        draw_line((right,bottom),(right,top),'FRAME')
        for j,st in enumerate([label+'   '+title,'数量 '+str(qty)+'     '+material]+detail.split('|')):
            txt((right+3*t,bottom+(14-2.5*j)*t),st,t*(1.3 if j==0 else .90))
        right+=W
    if full:
        for j,st in enumerate([label+'   '+title,*detail.split('|')]):
            txt((cx-Y/2,cy+Y/2-j*t*2.4),st,t*(1.22 if j==0 else .84))
    btm=bottom-5.5*t
    m.add_lwpolyline([(left,btm),(right,btm),(right,top),(left,top)],close=True,dxfattribs={'layer':'FRAME'})
    draw_line((left,bottom),(right,bottom),'FRAME')
    txt((left+2*t,bottom-2.7*t),'BTG-01  /  '+label+'   '+title+'     R01',1.17*t)
    txt((right-2*t,bottom-2.7*t),'mm    1:1    第一角法    方案参考，禁止直接投产',t*.94,Align.MIDDLE_RIGHT)
    zoom.extents(m,factor=1.08)
    doc.header['$EXTMIN']=(left,btm,0);doc.header['$EXTMAX']=(right,top,0)
    doc.saveas(file)
def generate(i):
    p=PART[i]; paths=json.loads((ROOT/'proj'/(i+'.json')).read_text())
    draw(BUILD/'02_Parts'/(i+'.dxf'),i,p['size'],p['name'],paths,p['material'],p['detail'],p['qty'])
def ga():
    paths={v:json.loads((ROOT/'proj'/('assm_full_'+v+'.json')).read_text()) for v in ['front','top','left']}
    draw(CAD/'BTG01_GA.dxf','GA01',(2840,1740.5,2638),'电池槽打磨机总图',paths,'整机',
        '虚线为工件参考包络|加工高度暂按工件高度解释|正投影省略观察板与隐藏线|回转中心在 X = 0、Y = 0|地面 Z = 0，承托面 Z = 650|外廓含拉手、接管及缸体|本图不可作为设备基础施工依据',1,True)
if __name__=='__main__':
    for i in (sys.argv[1:] or PART):
        if i!='GA':generate(i)
    ga()

