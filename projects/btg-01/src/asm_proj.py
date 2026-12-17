from projections import *
import os,time
from meshio_btg import *
from OCP.BRepBndLib import BRepBndLib
def run_assy(tag,sel,angles):
    for ang in angles:
        name=ROOT/'proj'/('assm_'+tag+'_'+ang+'.json')
        if name.exists():continue
        a=time.time();print(tag,ang,'start',flush=True)
        ass=cq.Assembly.load(str(BUILD/'01_CAD'/'BTG01.step'))
        shapes=[s.moved(loc) for s,nm,loc,col in ass if sel(nm.split('/')[-1].split('-')[0])]
        print(len(shapes),'shapes',round(time.time()-a,2),flush=True)
        comp=cq.Compound.makeCompound(shapes)
        paths=project(comp,ang)
        name.write_text(json.dumps(paths,separators=(',',':')),encoding='utf8')
        print(tag,ang,len(paths['v']),len(paths['h']),round(time.time()-a,2),flush=True)
if __name__=='__main__':
    run_assy('full',lambda i:i not in ['K10'],['front','top','left'])
    run_assy('tool',lambda i:i.startswith('E') and i not in ['E21','E22'] or i in ['S03','S02'],['front','left','top'])

