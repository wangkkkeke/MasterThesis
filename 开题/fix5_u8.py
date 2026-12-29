# -*- coding: utf-8 -*-
import os
os.chdir(r'd:\WK\开题')

with open('开题报告正文.md', encoding='utf-8') as f:
    text = f.read()
text = text.replace('\r\n', '\n')

replacements = [
    # 1: 同一连续部件加举例（仅第一处）
    (
        '在同一连续部件内，远场采用纯 FEM 描述且不布置颗粒',
        '在同一连续部件（如岩石试件、岩柱、岩梁及含预制裂纹岩板等连续体构件）内，远场采用纯 FEM 描述且不布置颗粒',
    ),
    # 2: §2.2 多默认重叠共存
    (
        '现有共生耦合研究多默认 FEM 与 DEM 在较大范围内重叠共存，导致裂纹尚未扩展的未破裂阶段，仍须维持庞大的颗粒网络与海量接触检索[A22, A33]。',
        '部分共生耦合研究采用桥接域（Bridging Domain）或 Arlequin 等重叠域策略，在重叠区域内同时保留连续与离散描述，因此在裂纹尚未扩展阶段仍需维持较大规模的颗粒体系与接触检索[A22, A33]。',
    ),
    # 3a: 界面 Ghost 力
    (
        '界面 Ghost 力',
        '界面力残差（Ghost Force）',
    ),
    # 3b: Ghost 力（独立）
    (
        'Ghost 力',
        '界面力残差（Ghost Force）',
    ),
    # 4a: 临界时间步失配
    (
        '临界时间步失配',
        '临界时间步不匹配',
    ),
    # 4b: 时间步失配（不含"临界"前缀的）
    (
        '时间步失配',
        '临界时间步不匹配',
    ),
    # 5: §3.2.2 InterfaceBond首段替换为安全表述
    (
        'FEM 连续域与 DEM 离散域的交界面上，采用 InterfaceBond 实现非匹配节点间的力学连接（见图 2）。在交界面上建立 1 根法向弹簧与 2 根切向弹簧；连续侧接触点运动由面节点经形函数插值得到，颗粒侧取质心运动，二者速度差经时间步长转化为相对位移增量，进而更新界面接触力并反作用于两侧自由度。',
        'InterfaceBond 用于建立 FEM 区域与 DEM 区域之间的界面约束关系（见图 2）。在界面处，通过识别两侧参与耦合的边界对象，建立法向与切向键连接，实现力与位移的跨域传递。键断裂前界面保持连续传力，键断裂后允许局部分离并由接触算法接管后续相互作用。其具体实现形式依赖于 MultiFracS 共生耦合框架。',
    ),
]

count = 0
for old, new in replacements:
    if old in text:
        n = text.count(old)
        text = text.replace(old, new)
        count += 1
        print(f'OK({n}): {old[:35]}')
    else:
        print(f'MISS: {old[:50]}')

with open('开题报告正文.md', 'w', encoding='utf-8', newline='\n') as f:
    f.write(text)

print(f'\n完成：{count}/{len(replacements)} 条替换成功')
