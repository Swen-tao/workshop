# -*- coding: utf-8 -*-
"""从设计源生成独立的新 CAD 目录。在命令行使用 --help 查看选项。"""
from pathlib import Path
import sys,os,runpy,csv,json,hashlib,argparse
SRC=Path(__file__).resolve().parent

def main():
    parser=argparse.ArgumentParser(description='电池槽打磨机 BTG-01 / R01')
    parser.add_argument('--out',type=Path,required=True,help='需为空的新输出目录')
    parser.add_argument('--drawings',action='store_true',help='同时按 STEP 重做三视图 DXF 和内圆柱面坐标表，需 ezdxf')
    parser.add_argument('--check',action='store_true',help='回读 STEP 和 DXF，原始方案另做 18 姿态与行程包络检查')
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('请以常规模式执行，勿禁用断言')
    import btg as b
    default=all(hashlib.sha256((SRC/f).read_bytes()).hexdigest()==v for f,v in json.loads((SRC/'R01.json').read_text(encoding='utf-8')).items())
    out=args.out.resolve()
    b.export(out)
    print('参考版几何源码一致',default,flush=True)
    # 使用相对文件名，兼容部分 Windows 版 STEP 导入器。
    os.chdir(out)
    os.environ['BTGDATA']='.'
    os.environ['BTGWORK']='CAD_work'
    import part_glb
    part_glb.run(Path('.'),create=True)
    if args.drawings:
        import projections as pro
        import dxf
        (pro.ROOT/'proj').mkdir(parents=True,exist_ok=True)
        for i in b.parts:pro.run(i);dxf.generate(i)
        if default:
            import asm_proj
            asm_proj.run_assy('full',lambda i:i!='K10',['front','left','top'])
            dxf.ga()
        else:print('设计已改动。总图 GA 的标注与工件包络另行确定，已导出单件 DXF。')
        runpy.run_path(str(SRC/'bores.py'))
        Path('boremap.json').rename(pro.ROOT/'boremap.json')
    if args.check:
        import step_verify
        ck=Path('06_校核');ck.mkdir(exist_ok=True)
        data=step_verify.verify('.')
        with (ck/'STEP_Check.csv').open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f)
            w.writerow(['回读相对路径','有效实体数','最大外形差 mm','最大中心差 mm','最大相对体积差','最大颜色差','透明度差（仅记录）','几何结果'])
            w.writerows(data)
        if default:
            import poses,range_check,joint_check
            q=poses.run()
            assert len(q)==18 and not any(t['overlap'] for t in q)
            (ck/'poses.json').write_text(json.dumps(q,ensure_ascii=False,indent=2),encoding='utf8')
            range_check.run(ck/'RangeCheck.csv')
            joint_check.run('.',ck/'JointCheck.csv')
            if args.drawings:
                runpy.run_path(str(SRC/'check_dxf.py'))
                Path('DXF_Check.csv').rename(ck/'DXF_Check.csv')
        else:
            print('设计已改动。姿态与行程脚本使用 R01 尺寸，请按新设计重新定义核对范围。')
    print('输出完成',out,flush=True)
if __name__=='__main__':main()

