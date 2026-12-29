# -*- coding: utf-8 -*-
path = r'd:\WK\开题\开题报告正文.md'

with open(path, 'rb') as f:
    raw = f.read()

if raw[:2] == b'\xff\xfe':
    text = raw[2:].decode('utf-16-le')
elif raw[:2] == b'\xfe\xff':
    text = raw[2:].decode('utf-16-be')
else:
    text = raw.decode('utf-8')

text = text.replace('\r\n', '\n').replace('\r', '\n')

replacements = [
    # 1. §1.2 line25 - 布置FEM与带键DEM共生子域 → 布置带键DEM颗粒 (InterfaceBond传力)
    (
        '仅在潜在破裂区布置 FEM 与带键 DEM 共生子域，通过界面键（InterfaceBond）传递力与变形',
        '仅在潜在破裂区布置带键 DEM 颗粒，通过界面键（InterfaceBond）与远场 FEM 区传递力与变形'
    ),
    # 2. §1.2 line27 - FEM–带键DEM共生子域的划分
    (
        '明确远场纯 FEM 区与潜在破裂区 FEM–带键 DEM 共生子域的划分及 InterfaceBond 连接方式',
        '明确远场纯 FEM 区与潜在破裂区带键 DEM 子域的划分及 InterfaceBond 连接方式'
    ),
    # 3. §2.6 - 布置FEM与带键DEM共生子域（切入点）
    (
        '仅在潜在破裂区布置 FEM 与带键 DEM 共生子域，并以界面键连接（InterfaceBond）作为核心协调机制实现跨域力与变形的传递',
        '仅在潜在破裂区布置带键 DEM 颗粒，并以界面键连接（InterfaceBond）作为核心协调机制实现跨域力与变形的传递'
    ),
    # 4. §二 intro - 布置FEM与带键DEM共生子域
    (
        '仅在潜在破裂区布置 FEM 与带键 DEM 共生子域，经 InterfaceBond 传递力与变形',
        '仅在潜在破裂区布置带键 DEM 颗粒，经 InterfaceBond 与远场 FEM 区传递力与变形'
    ),
    # 5. §2.1 - 潜在破裂区FEM–带键DEM共生子域
    (
        '在同一连续部件内划分远场纯 FEM 区与潜在破裂区 FEM–带键 DEM 共生子域',
        '在同一连续部件内划分远场纯 FEM 区与潜在破裂区带键 DEM 子域'
    ),
    # 6. §3.2.1 - 同时布置FEM网格与带键连接的DEM颗粒（最严重）
    (
        '潜在破裂区域同时布置 FEM 网格与带键连接的 DEM 颗粒，两类子域在同一物理部件内同步求解',
        '潜在破裂区域布置带键连接的 DEM 颗粒；FEM 网格仅保留于远场区，两类子域在同一物理部件内同步求解'
    ),
    # 7. §3.3.1 - 破裂区布置FEM网格及DEM颗粒
    (
        '破裂区布置 FEM 网格及 DEM 颗粒，远场区仅保留 FEM 网格',
        '破裂区布置 DEM 颗粒，远场区仅保留 FEM 网格'
    ),
    # 8. Table1 拉伸杆 模型列
    (
        '远场 FEM + 破裂区 FEM–DEM 预分区；弹性参数见表 2',
        '远场纯 FEM + 破裂区纯 DEM 颗粒；弹性参数见表 2'
    ),
    # 9. Table1 巴西劈裂 模型列 - 含预制交叉裂纹+FEM-DEM共生
    (
        '圆柱试件，中心预制交叉裂纹，倾角 α 多工况；潜在破裂区 FEM–DEM 共生',
        '圆柱试件，中部矩形 DEM 颗粒区，两侧 FEM 四面体网格；不设预制裂纹；中部子域以 InterfaceBond 连接'
    ),
    # 10. §3.4 拉伸杆段落
    (
        '在潜在破裂区布置 FEM–DEM 共生子域，远场保持纯 FEM',
        '在潜在破裂区布置带键 DEM 颗粒，远场保持纯 FEM'
    ),
    # 11. §3.4 巴西劈裂段落 - 含预制交叉裂纹+FEM-DEM共生子域+倾角
    (
        '建立含预制交叉裂纹的圆柱试件模型，在潜在破裂区布置 FEM–DEM 共生子域。通过不同预制裂纹倾角，考察 InterfaceBond 拉伸/剪切失效的时空分布；将局部共生结果与已有数值/试验结果对比，重点比对裂纹起裂位置、扩展过程及最终破坏模式。',
        '建立圆柱试件模型，中部设矩形 DEM 颗粒区，两侧为 FEM 四面体网格，以 InterfaceBond 连接子域界面。不设预制裂纹，通过径向对压加载，考察 DEM 颗粒区内 InterfaceBond 键的拉伸/剪切失效分布，验证共生耦合模型对拉剪混合开裂的模拟能力；将局部共生结果与已有数值/试验结果对比，重点比对起裂位置、扩展过程及最终破坏模式。'
    ),
    # 12. §3.4 模式I裂纹板段落 - FEM–带键DEM
    (
        '中间含预制缺口的潜在破裂区 FEM–带键 DEM，层状斜界面以 InterfaceBond 连接',
        '中间含预制缺口的潜在破裂区带键 DEM 颗粒，层状斜界面以 InterfaceBond 连接'
    ),
    # 13. §3.5 技术路线图文字
    (
        '破裂区 FEM–DEM 共生区',
        '破裂区 DEM 颗粒区'
    ),
    # 14. §3.3.1 建立算例 - 共生子域划分
    (
        '按预分区原则划分远场纯 FEM 区与潜在破裂区；破裂区布置 FEM 网格及 DEM 颗粒，远场区仅保留 FEM 网格',
        '按预分区原则划分远场纯 FEM 区与潜在破裂区；破裂区布置 DEM 颗粒，远场区仅保留 FEM 网格'
    ),
]

count = 0
for old, new in replacements:
    if old in text:
        text = text.replace(old, new)
        count += 1
        print(f'[OK] {old[:40]}')
    else:
        print(f'[MISS] {old[:60]}')

with open(path, 'w', encoding='utf-8', newline='\n') as f:
    f.write(text)

print(f'\n完成：{count}/{len(replacements)} 处替换成功')
