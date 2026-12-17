# -*- coding: utf-8 -*-
"""仅适用于给定的 BTG-01 R01 名义几何。用包络核对三轴相对位移与退让后的换面。
仅处理刚性实体，未模拟压紧、开门、砂轮自转、各轴动态过程和机电控制。
同运动组内部相对位置不变，沿用 poses.py 的首态全装配核对。
"""
from pathlib import Path
from itertools import combinations
import csv,math,sys
import numpy as np
import btg as b

def run(file):
    b.build()
    assert (b.W,b.D,b.H,b.fixture)==(600,600,1200,650)
    assert (b.P['x_retract'],b.Y0,b.H0,b.idx)==(0,0,1200,0)
    assert (b.TR['retract_max'],b.TR['y_half'],b.TR['z_low'],b.TR['z_high'])==(188,275,650,1850)
    items=b.inst+[dict(uid='REF',part='REF',motion='turn',p=(0,0,1250),rz=0)]
    assert len(items)==230 and all(t['rz']==0 for t in items)
    shifts={'fixed':(0,0,0),'turn':(0,0,0),'y':(0,1,0),'yz':(0,1,1),'xyz':(1,1,1)}
    coeff=np.array([shifts[t['motion']] for t in items])
    centers=np.array([t['p'] for t in items],float)
    hl=np.array([b.parts[a['part']]['size'] if a['part']!='REF' else [600,600,1200] for a in items],float)/2
    axis={'B02':('Y',25,1070,550,0),'C05':('Z',32,1800,1200,-50),'D03':('X',20,466,188,94)}
    rod_to_nut={'B02':'B06','C05':'C10','D03':'D07'}
    def item(a):return b.sh[a['part']].located(b.located(a))
    def vol(s):return sum(abs(t.Volume()) for t in s.Solids())
    def contains(cap,base):
        delta=vol(base.cut(cap))
        assert delta<1e-4,delta
        return delta
    def qualify(a,t,phase):
        i=a['part'];j=t['part']
        if i in rod_to_nut:
            assert j==rod_to_nut[i] and phase==0
            ax,d,l,dt,delta=axis[i];pos=list(a['p']);pos['XYZ'.index(ax)]+=delta
            cap=b.cy(d,l+dt,ax,*pos)
            assert tuple(b.parts[i]['size'])==tuple(l if h==ax else d for h in 'XYZ')
            # 三根轴均建为同轴等截面圆柱。检查两端极限放置均被覆盖。
            for q in (delta-dt/2,delta+dt/2):
                vec=np.array(b.axis[ax])*q
                contains(cap,item(a).translate(tuple(vec.tolist())))
            return vol(item(t).intersect(cap)), '沿轴线扩展丝杠圆柱，覆盖相对滑动'
        if (i,j)==('C03','C11'):
            assert phase==0
            q=t['p']; assert tuple(b.parts['C11']['size'])==(34,500,360)
            cap=b.box(34,500,1560,q[0],q[1],1250)
            for dz in (-550,650):contains(cap,item(t).translate((0,0,dz)))
            return vol(item(a).intersect(cap)), '以鞍板全升降行程的外包长方体核对筋板'
        if t['motion']=='turn':
            a,t=t,a;i,j=j,i
        assert a['motion']=='turn' and t['motion']=='fixed',(i,j)
        if i=='F06':
            assert j in ('S04','F05','F12')
            cap=b.ring(392,340,36,z=456)
        elif i=='F07':
            assert j in ('F04','F05','F12','F13')
            cap=b.join(b.cy(100,42,z=437),b.cy(164,16,z=466))
        else:raise AssertionError((i,j))
        contains(cap,item(a))
        return vol(cap.intersect(item(t))), '将随转件替换为同轴整周环形或阶梯圆柱包络'
    rows=[];tally=[]
    for phase in range(2):
        stage=['正对进给','退让换面'][phase]
        # 正对状态下 X 退让 0～188。换面时固定在 188。两阶段 Y、Z 均取全范围。
        low=np.array([-188,-275,-550]);high=np.array([(-188 if phase else 0),275,650])
        half=hl.copy()
        if phase:
            for k,t in enumerate(items):
                if t['motion']!='turn':continue
                assert np.allclose(centers[k,:2],[0,0])
                if t['part'] in ('REF','G07','G08','F10','F11'):
                    half[k,:2]=math.hypot(*half[k,:2])
                else:
                    # 同轴回转件的外轮廓均由主脚本中的封闭整圆限定。
                    assert t['part'] in ('F06','F07','F08','F09','G06') and half[k,0]==half[k,1]
                    cap=b.cy(2*half[k,0],2*half[k,2],z=centers[k,2])
                    contains(cap,item(t))
        total=0;count=0
        for u,v in combinations(range(len(items)),2):
            a,t=items[u],items[v]
            if a['motion']==t['motion']:continue
            if phase and 'turn' not in (a['motion'],t['motion']):continue
            total+=1
            d=coeff[u]-coeff[v];o=centers[u]-centers[v]
            # 共同平移在相对坐标系中消去，逐轴计算最小可能中心距离。
            near=np.maximum(o+np.minimum(d*low,d*high),-o-np.maximum(d*low,d*high))
            if not np.all(near<half[u]+half[v]-1e-5):continue
            count+=1
            volume,method=qualify(a,t,phase)
            rows.append([stage,a['uid'],t['uid'],method,round(volume,8),'未超阈值' if volume<=.001 else '需复核'])
            assert volume<=.001,(u,v,volume)
        tally.append((total,count))
        print(stage,'relative pairs',total,'retained',count,'excluded',total-count,flush=True)
    assert [n for t,n in tally]==[15,10] and len(rows)==25
    with Path(file).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(['阶段','实例一','实例二','复核包络','公共体积 mm³','结果']);w.writerows(rows)
    return tally
if __name__=='__main__':run(sys.argv[1])

