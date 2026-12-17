# -*- coding: utf-8 -*-
"""从总装 GLB 抽取各图号独立网格，保留局部原点、颜色、法线与米制。"""
from pathlib import Path
import sys,json,struct
import numpy as np
from copy import deepcopy

def glb(path):
    b=path.read_bytes()
    sig,vs,nbytes,njson,tag=struct.unpack('<4sIII4s',b[:20])
    assert sig==b'glTF' and vs==2 and nbytes==len(b) and tag==b'JSON'
    assert not njson%4
    doc=json.loads(b[20:20+njson])
    cnt,tag=struct.unpack('<I4s',b[20+njson:28+njson])
    block=b[28+njson:]
    assert tag==b'BIN\x00' and cnt==len(block)==doc['buffers'][0]['byteLength']
    assert len(doc['accessors'])==len(doc['bufferViews'])==3*len(doc['meshes'])
    return doc,block

def arr(doc,block,a):
    it=doc['accessors'][a]
    view=doc['bufferViews'][it['bufferView']]
    assert view['buffer']==0 and view['byteOffset']%4==view['byteLength']%4==0
    dtype={5126:'<f4',5125:'<u4'}[it['componentType']]
    w={'VEC3':3,'SCALAR':1}[it['type']]
    assert view['byteLength']==4*w*it['count']
    result=np.frombuffer(block,dtype=dtype,count=it['count']*w,offset=view['byteOffset']).reshape(it['count'],w)
    assert np.isfinite(result).all()
    if w==3:
        assert np.allclose(result.min(0),it['min']) and np.allclose(result.max(0),it['max'])
    return result

def check_mesh(doc,b,m,cfg):
    id=m['name'];p=m['primitives'][0]
    vertices=arr(doc,b,p['attributes']['POSITION'])
    norms=arr(doc,b,p['attributes']['NORMAL'])
    faces=arr(doc,b,p['indices'])
    assert len(vertices)==len(norms) and np.allclose(np.linalg.norm(norms,axis=1),1,atol=.000001),id
    assert faces.max()<len(vertices) and len(faces)==3*cfg['triangles'],id
    q=np.ptp(vertices,axis=0)[[0,2,1]]*1000
    assert np.abs(q-cfg['size']).max()<.025,(id,q,cfg['size'])
    assert doc['materials'][p['material']]['name']==id
    return np.abs(q-cfg['size']).max()

def save(dest,doc,block):
    raw=json.dumps(doc,ensure_ascii=False,separators=(',',':')).encode('utf8')
    raw+=b' '*(-len(raw)%4)
    dest.write_bytes(struct.pack('<4sIII4s',b'glTF',2,28+len(raw)+len(block),len(raw),b'JSON')+raw+struct.pack('<I4s',len(block),b'BIN\x00')+block)

def run(root,create=False):
    cad=root/'01_CAD'
    dst=root/'04_预览'/'GLB'
    cfg=json.loads((cad/'model.json').read_text(encoding='utf8'))
    if create: dst.mkdir(exist_ok=True,parents=True)
    doc,buf=glb(cad/'BTG01.glb')
    nodes=doc['nodes']; key={a['uid']:a for a in cfg['instances']}
    assert len(nodes)==1+len(key)+len(cfg['groups'])
    checked=set()
    for g in nodes[0]['children']:
        grp=nodes[g];group=grp['name'].split()[0]
        assert len(grp['children'])==cfg['groups'][group]['qty']
        for n in grp['children']:
            a=nodes[n];uid=a['name'];it=key[uid]
            assert uid not in checked and group==it['group']==a['extras']['group']
            checked.add(uid)
            u,v,w=it['p'];q=np.deg2rad(it['rz'])/2
            assert doc['meshes'][a['mesh']]['name']==it['part']
            assert np.allclose(a['translation'],np.array([u,w,-v])*.001)
            assert np.allclose(a['rotation'],[0,np.sin(q),0,np.cos(q)])
    assert checked==set(key)
    assert len(doc['meshes'])==len(cfg['parts'])
    assert {m['name'] for m in doc['meshes']}==set(cfg['parts'])
    worst=0;triangles=0
    for m in doc['meshes']:
        id=m['name'];p=cfg['parts'][id]
        worst=max(worst,check_mesh(doc,buf,m,p));triangles+=p['qty']*p['triangles']
        temp=deepcopy(m);s=temp['primitives'][0]
        subs=[s['attributes']['POSITION'],s['attributes']['NORMAL'],s['indices']]
        nm=s['material'];s['material']=0;s['attributes']={'POSITION':0,'NORMAL':1};s['indices']=2
        dstfile=dst/(id+'.glb')
        glbdoc={'asset':doc['asset'],'scene':0,'scenes':[{'nodes':[0]}],'nodes':[{'name':id+' '+p['name'],'mesh':0}],
           'meshes':[temp],'materials':[doc['materials'][nm]],'buffers':[{}],'accessors':[],'bufferViews':[]}
        bb=bytearray()
        for i,a in enumerate(subs):
            acc=deepcopy(doc['accessors'][a]);v=deepcopy(doc['bufferViews'][acc['bufferView']])
            beg=v['byteOffset'];sz=v['byteLength']
            acc['bufferView']=i;v['byteOffset']=len(bb)
            bb.extend(buf[beg:beg+sz]);glbdoc['accessors'].append(acc);glbdoc['bufferViews'].append(v)
        glbdoc['buffers'][0]['byteLength']=len(bb)
        if create:save(dstfile,glbdoc,bytes(bb))
        g2,b2=glb(dstfile)
        assert g2==glbdoc and b2==bytes(bb),id
        check_mesh(g2,b2,g2['meshes'][0],p)
    print(len(checked),'instances;',len(doc['meshes']),'parts;',triangles,'triangles; max mesh bbox delta',float(worst),'mm')
if __name__=='__main__':
    run(Path(sys.argv[1]).resolve(),create='--export' in sys.argv)

