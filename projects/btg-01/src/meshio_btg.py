from pathlib import Path
import struct,json,math,os
import numpy as np
ROOT=Path(os.environ.get('BTGWORK',Path(__file__).resolve().parent))
BUILD=Path(os.environ.get('BTGDATA',ROOT/'build01'))
CAD=BUILD/'01_CAD'
M=json.loads((CAD/'model.json').read_text(encoding='utf8'))
PART=M['parts'];INST=M['instances'];GROUP=M['groups']
def parseglb(path):
    data=path.read_bytes()
    magic,version,length,jslen,_=struct.unpack('<4sIII4s',data[:20])
    assert magic==b'glTF' and version==2 and length==len(data)
    doc=json.loads(data[20:20+jslen]); bulk=20+jslen+8
    def acc(i):
        a=doc['accessors'][i];v=doc['bufferViews'][a['bufferView']]
        ty={5126:'<f4',5125:'<u4',5123:'<u2'}[a['componentType']]
        return np.frombuffer(data,dtype=ty,count=v['byteLength']//np.dtype(ty).itemsize,offset=bulk+v['byteOffset']).reshape(-1,3)
    def zup(x):return x[:,[0,2,1]]*np.array([1,-1,1],dtype=np.float32)
    result={}
    for mesh in doc['meshes']:
        p=mesh['primitives'][0]
        result[mesh['name']]=(zup(acc(p['attributes']['POSITION']))*1000,zup(acc(p['attributes']['NORMAL'])),acc(p['indices']))
    return doc,result
GLB,GEO=parseglb(CAD/'BTG01.glb')
def matz(deg):
    u=math.cos(math.radians(deg));v=math.sin(math.radians(deg))
    return np.array([[u,v,0],[-v,u,0],[0,0,1]],dtype=np.float32)
def positioned(items,explode=0):
    dd=[]
    for a in items:
        i=a['part'];p=PART[i];v,n,f=GEO[i];t=matz(a['rz'])
        pos=np.array(a['p'],dtype=np.float32)+np.array(a['exp'],dtype=np.float32)*explode
        dd.append((a['uid'],p,v@t+pos,n@t,f))
    return dd
def rgbhex(h):
    return [int(h[i:i+2],16)/255 for i in [1,3,5]]
def unit(x):
    x=np.asarray(x);return x/np.linalg.norm(x)
def cam(view):
    d=unit(view);z=np.array((0,0,1)) if abs(d[2])<.98 else np.array([0,1,0])
    u=unit(np.cross(z,d));v=unit(np.cross(d,u))
    return np.array([u,v,d])

