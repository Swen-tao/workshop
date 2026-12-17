from meshio_btg import *
import ezdxf,csv
from collections import Counter
with open('DXF_Check.csv','w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['图号','单位','尺寸标注数','可见图元','隐藏图元','轴测图元','尺寸值 mm','审计错误','审计修复'])
    for i in [*PART,'GA']:
        p=BUILD/'02_Parts'/(i+'.dxf') if i!='GA' else CAD/'BTG01_GA.dxf'
        d=ezdxf.readfile(p);a=d.audit()
        assert not a.has_errors and not a.fixes,(i,a.errors,a.fixes)
        assert d.units==4
        ls=Counter(e.dxf.layer for e in d.modelspace())
        vv=[round(e.get_measurement(),5) for e in d.modelspace().query('DIMENSION')]
        if i=='GA': expected=[2840,2638,1740.5,1740.5,1200,600,650]
        else:
            x,y,z=PART[i]['size'];expected=[x,z,y,y];assert ls['AXONOMETRIC']>=3,i
        assert np.allclose(vv,expected,atol=1e-4) and ls['VISIBLE']>0,(i,vv,expected)
        w.writerow([i,'mm',len(vv),ls['VISIBLE'],ls['HIDDEN'],ls['AXONOMETRIC'],' / '.join(map(str,vv)),len(a.errors),len(a.fixes)])
print('DXF',len(PART)+1,'verified')

