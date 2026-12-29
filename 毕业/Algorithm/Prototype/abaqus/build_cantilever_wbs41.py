# -*- coding: utf-8 -*-
"""
Abaqus/CAE script — Cantilever WBS-4.1 (thesis reference case)
Run on the Abaqus PC:
  cd <folder containing this file>
  abaqus cae noGUI=build_cantilever_wbs41.py

Or with full launcher:
  "E:\\SIMULIA\\EstProducts\\2024\\win_b64\\resources\\install\\cmdDirFeature\\launcher.bat" cae noGUI=build_cantilever_wbs41.py

Output:
  cantilever_wbs41.cae
  cantilever_wbs41.odb
  abaqus_cantilever_tip.csv  (history export for Prototype comparison)
"""
from __future__ import print_function
import os
import csv
import sys

from abaqus import *
from abaqusConstants import *
import regionToolset
import mesh

# ---- WBS-4.1 frozen parameters (match Prototype driver_f2_pure_fem_cantilever.c) ----
L = 1.0
W = 0.01
H = 0.01
NX = 12
NY = 2
NZ = 2
E_MOD = 6.0e10
NU = 0.20
RHO = 2000.0
FZ = -80.0
T_RAMP = 0.001
DT = 1.0e-7
T_PERIOD = 0.5
DAMP_ALPHA = 60.0
JOB_NAME = 'cantilever_wbs41'
MODEL_NAME = 'Cantilever_WBS41'

def resolve_workdir():
    """Abaqus noGUI 常在 code\\bin 启动；尽量定位脚本真实目录。"""
    if '__file__' in globals():
        return os.path.dirname(os.path.abspath(__file__))
    for arg in sys.argv:
        if arg.endswith('.py'):
            ap = os.path.abspath(arg)
            if os.path.isfile(ap):
                return os.path.dirname(ap)
    env = os.environ.get('WBS41_WORKDIR', '')
    if env and os.path.isdir(env):
        return os.path.abspath(env)
    for cand in ('E:\\', os.getcwd()):
        if cand and os.path.isfile(os.path.join(cand, 'build_cantilever_wbs41.py')):
            return os.path.abspath(cand)
    return os.path.abspath(os.getcwd())


def locate_inp(job_name):
    for d in (WORKDIR, os.getcwd()):
        p = os.path.join(d, job_name + '.inp')
        if os.path.isfile(p):
            return os.path.abspath(p)
    raise IOError('cannot find %s.inp under WORKDIR=%s cwd=%s' %
                  (job_name, WORKDIR, os.getcwd()))


WORKDIR = resolve_workdir()
os.chdir(WORKDIR)
CSV_OUT = os.path.join(WORKDIR, 'abaqus_cantilever_tip.csv')
print('[WBS41] WORKDIR=%s cwd=%s' % (WORKDIR, os.getcwd()))

# ---- build model ----
if MODEL_NAME in mdb.models.keys():
    del mdb.models[MODEL_NAME]
model = mdb.Model(name=MODEL_NAME)

def is_c3d4(etype):
    return 'C3D4' in str(etype).upper()


def node_index(ix, iy, iz, nxp, nyp):
    return ix + nxp * (iy + nyp * iz)


def build_prototype_orphan_part(model_obj, nx, ny, nz, length, width, height):
    nxp, nyp, nzp = nx + 1, ny + 1, nz + 1
    dx = length / float(nx)
    dy = width / float(ny)
    dz = height / float(nz)
    n_nodes = nxp * nyp * nzp
    n_tets = nx * ny * nz * 5

    part_obj = model_obj.Part(name='Beam', dimensionality=THREE_D,
                              type=DEFORMABLE_BODY)
    node_map = {}
    for iz in range(nzp):
        for iy in range(nyp):
            for ix in range(nxp):
                nid = node_index(ix, iy, iz, nxp, nyp)
                x = dx * float(ix)
                y = dy * float(iy) - 0.5 * width
                z = dz * float(iz) - 0.5 * height
                node_map[nid] = part_obj.Node(coordinates=(x, y, z), label=nid + 1)

    elem_label = 1
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                loc = [
                    node_index(ix, iy, iz, nxp, nyp),
                    node_index(ix + 1, iy, iz, nxp, nyp),
                    node_index(ix + 1, iy + 1, iz, nxp, nyp),
                    node_index(ix, iy + 1, iz, nxp, nyp),
                    node_index(ix, iy, iz + 1, nxp, nyp),
                    node_index(ix + 1, iy, iz + 1, nxp, nyp),
                    node_index(ix + 1, iy + 1, iz + 1, nxp, nyp),
                    node_index(ix, iy + 1, iz + 1, nxp, nyp),
                ]
                splits = ((0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6),
                          (3, 4, 6, 7), (1, 3, 4, 6))
                for a, b, c, d in splits:
                    nodes = (node_map[loc[a]], node_map[loc[b]],
                             node_map[loc[c]], node_map[loc[d]])
                    part_obj.Element(nodes=nodes, elemShape=TET4, label=elem_label)
                    elem_label += 1

    part_obj = part_obj.PartFromMesh(name='Beam', copySets=OFF)
    elem_type = mesh.ElemType(elemCode=C3D4, elemLibrary=EXPLICIT)
    part_obj.setElementType(regions=(part_obj.elements,), elemTypes=(elem_type,))

    root_labels = []
    tip_labels = []
    for iz in range(nzp):
        for iy in range(nyp):
            root_labels.append(node_index(0, iy, iz, nxp, nyp) + 1)
            tip_labels.append(node_index(nx, iy, iz, nxp, nyp) + 1)
    root_labels = tuple(sorted(set(root_labels)))
    tip_labels = tuple(sorted(set(tip_labels)))
    part_obj.Set(name='ROOT', nodes=part_obj.nodes.sequenceFromLabels(labels=root_labels))
    part_obj.Set(name='TIP', nodes=part_obj.nodes.sequenceFromLabels(labels=tip_labels))

    ne = len(part_obj.elements)
    nn = len(part_obj.nodes)
    et = part_obj.elements[0].type if ne else 'NONE'
    print('[WBS41] orphan mesh nodes=%d elements=%d type=%s (target %d/%d)' %
          (nn, ne, et, n_nodes, n_tets))
    if nn != n_nodes or ne != n_tets:
        raise RuntimeError('orphan mesh mismatch nodes=%d elems=%d' % (nn, ne))
    if not is_c3d4(et):
        raise RuntimeError('orphan mesh type %s != C3D4' % et)
    return part_obj, tip_labels


# Material / section
mat = model.Material(name='SteelLike')
mat.Density(table=((RHO,),))
mat.Elastic(table=((E_MOD, NU),))
mat.Damping(alpha=DAMP_ALPHA, beta=0.0)
print('[WBS41] material damping alpha=%g (match Prototype fem_set_damping)' % DAMP_ALPHA)
model.HomogeneousSolidSection(name='Sec1', material='SteelLike', thickness=None)

part, tip_labels_tuple = build_prototype_orphan_part(model, NX, NY, NZ, L, W, H)
region = regionToolset.Region(elements=part.elements)
part.SectionAssignment(region=region, sectionName='Sec1')
print('[WBS41] ROOT=%d TIP=%d' %
      (len(part.sets['ROOT'].nodes), len(part.sets['TIP'].nodes)))

# Assembly
a = model.rootAssembly
inst = a.Instance(name='Beam-1', part=part, dependent=ON)
a.regenerate()
print('[WBS41] assembly nodes=%d elements=%d bbox x=[%.6f, %.6f]' %
      (len(inst.nodes), len(inst.elements),
       min(n.coordinates[0] for n in inst.nodes),
       max(n.coordinates[0] for n in inst.nodes)))
if len(inst.elements) == 0:
    raise RuntimeError('assembly has zero elements')

# Step: explicit dynamics + quasi-static（Prototype: damp=60, t_ramp=1e-3, 0.12s）
model.ExplicitDynamicsStep(name='Step-1', previous='Initial', timePeriod=T_PERIOD,
                           improvedDtMethod=ON)
try:
    model.steps['Step-1'].setValues(fixedIncrement=DT)
except Exception:
    model.steps['Step-1'].setValues(maxIncrement=DT)
try:
    model.steps['Step-1'].setValues(quasiStatic=1.0)
    print('[WBS41] quasiStatic=1.0')
except Exception as exc:
    print('[WBS41] quasiStatic skipped:', exc)
try:
    model.steps['Step-1'].setValues(linearBulkViscosity=0.15,
                                    quadraticBulkViscosity=1.2)
except Exception:
    pass

# Amplitude: 0->1 in T_RAMP，之后保持（与 Prototype 线性 ramp 一致）
model.TabularAmplitude(name='RAMP', timeSpan=STEP, smooth=SOLVER_DEFAULT,
                       data=((0.0, 0.0), (T_RAMP, 1.0), (T_PERIOD, 1.0)))
print('[WBS41] step T_PERIOD=%g T_RAMP=%g dt=%g' % (T_PERIOD, T_RAMP, DT))

# BC: 固定 x=0 节点（与 Prototype fem_fix_node 一致）
root_region = regionToolset.Region(nodes=inst.sets['ROOT'].nodes)
model.EncastreBC(name='FixedRoot', createStepName='Initial', region=root_region)

# Load: 尖端总力 -80 N
tip_region = regionToolset.Region(nodes=inst.sets['TIP'].nodes)
ntip = len(tip_labels_tuple)
try:
    model.ConcentratedForce(name='TipLoad', createStepName='Step-1',
                            region=tip_region, cf3=FZ, amplitude='RAMP',
                            distributionType=TOTAL_FORCE)
    print('[WBS41] load TOTAL_FORCE cf3=%g' % FZ)
except Exception as exc:
    model.ConcentratedForce(name='TipLoad', createStepName='Step-1',
                            region=tip_region, cf3=FZ / ntip, amplitude='RAMP',
                            distributionType=UNIFORM)
    print('[WBS41] TOTAL_FORCE unavailable (%s); per-node cf3=%g (n=%d)' %
          (exc, FZ / ntip, ntip))

# 2024 无 HistoryOutputRequest；用 CAE 直接提交 + ODB 场量导出 CSV
tip_labels = list(tip_labels_tuple)
print('[WBS41] TIP nodes n=%d labels=%s...' % (len(tip_labels), str(tip_labels[:5])))

# 尝试降低场输出频率（API 不存在则忽略，用 ODB 默认场输出）
try:
    model.FieldOutputRequest(name='F-TIP', createStepName='Step-1',
                             variables=('U', 'V'), frequency=500, region=tip_region)
except AttributeError:
    print('[WBS41] FieldOutputRequest API missing; use default field output')

def export_csv_from_odb(odb_path, csv_path, tip_node_labels):
    from odbAccess import openOdb

    odb = openOdb(path=odb_path, readOnly=True)
    step = odb.steps['Step-1']
    rows = []

    # 1) try history regions (node TIP)
    keys = step.historyRegions.keys()
    picked = []
    for k in keys:
        ku = k.upper()
        if 'TIP' in ku and 'NODE' in ku:
            picked.append(k)
    if not picked:
        for k in keys:
            if 'NODE' in k.upper():
                picked.append(k)

    if picked:
        time_data = {}
        for k in picked:
            hr = step.historyRegions[k]
            for var in ('U1', 'U2', 'U3', 'V1', 'V2', 'V3'):
                if var not in hr.historyOutputs:
                    continue
                for t, v in hr.historyOutputs[var].data:
                    if t not in time_data:
                        time_data[t] = {}
                    # 多节点时取平均
                    if var not in time_data[t]:
                        time_data[t][var] = [v]
                    else:
                        time_data[t][var].append(v)
        for t in sorted(time_data.keys()):
            d = time_data[t]
            rows.append([
                t,
                sum(d.get('U1', [0.0])) / max(len(d.get('U1', [1])), 1),
                sum(d.get('U2', [0.0])) / max(len(d.get('U2', [1])), 1),
                sum(d.get('U3', [0.0])) / max(len(d.get('U3', [1])), 1),
                sum(d.get('V1', [0.0])) / max(len(d.get('V1', [1])), 1),
                sum(d.get('V2', [0.0])) / max(len(d.get('V2', [1])), 1),
                sum(d.get('V3', [0.0])) / max(len(d.get('V3', [1])), 1),
            ])

    # 2) fallback: field U/V on TIP nodes, average per frame
    if not rows:
        print('[WBS41] no history; fallback to field output average on TIP nodes')
        inst_key = odb.rootAssembly.instances.keys()[0]
        inst = odb.rootAssembly.instances[inst_key]
        label_set = set(tip_node_labels)
        for frame in step.frames:
            t = frame.frameValue
            u = frame.fieldOutputs['U']
            v = frame.fieldOutputs['V']
            su = u.getSubset(region=inst)
            sv = v.getSubset(region=inst)
            u1 = u2 = u3 = v1 = v2 = v3 = 0.0
            n = 0
            for val in su.values:
                if val.nodeLabel not in label_set:
                    continue
                u1 += val.data[0]
                u2 += val.data[1]
                u3 += val.data[2]
                n += 1
            for val in sv.values:
                if val.nodeLabel not in label_set:
                    continue
                v1 += val.data[0]
                v2 += val.data[1]
                v3 += val.data[2]
            if n > 0:
                rows.append([t, u1 / n, u2 / n, u3 / n, v1 / n, v2 / n, v3 / n])

    with open(csv_path, 'w') as fp:
        fp.write('time,tip_Ux,tip_Uy,tip_Uz,tip_Vx,tip_Vy,tip_Vz\n')
        for r in rows:
            fp.write(','.join('%.16e' % x for x in r) + '\n')
    print('[WBS41] wrote %s n=%d' % (csv_path, len(rows)))
    if rows:
        r = rows[-1]
        uz_min = min(r[3] for r in rows)
        t_at_min = rows[[r[3] for r in rows].index(uz_min)][0]
        print('[WBS41] final t=%.4f Uz=%.6e Vz=%.6e' % (r[0], r[3], r[6]))
        print('[WBS41] peak Uz=%.6e at t=%.4f (analytic ~ -5.33e-1)' %
              (uz_min, t_at_min))
    odb.close()

# Job: 直接从 CAE 模型提交（不 patch inp，避免 pre.exe 语法错误）
if JOB_NAME in mdb.jobs.keys():
    del mdb.jobs[JOB_NAME]
cae_path = os.path.join(WORKDIR, JOB_NAME + '.cae')
mdb.saveAs(pathName=cae_path)

job = mdb.Job(name=JOB_NAME, model=MODEL_NAME, type=ANALYSIS,
              explicitPrecision=SINGLE, nodalOutputPrecision=SINGLE,
              description='Thesis WBS-4.1 cantilever reference',
              parallelizationMethodExplicit=DOMAIN, numDomains=1,
              multiprocessingMode=DEFAULT, numCpus=1, numGPUs=0,
              scratch=WORKDIR)
try:
    job.writeInput(consistencyChecking=OFF)
    print('[WBS41] wrote inp (reference only):', locate_inp(JOB_NAME))
except Exception as exc:
    print('[WBS41] writeInput skipped:', exc)

print('[WBS41] submitting job %s from CAE model ...' % JOB_NAME)
job.submit(consistencyChecking=OFF)
job.waitForCompletion()
print('[WBS41] job status:', job.status)

try:
    odb_path = locate_inp(JOB_NAME).replace('.inp', '.odb')
    if not os.path.isfile(odb_path):
        odb_path = os.path.join(WORKDIR, JOB_NAME + '.odb')
    export_csv_from_odb(odb_path, CSV_OUT, tip_labels)
except Exception as exc:
    print('[WBS41] CSV export failed:', exc)
    print('[WBS41] Manual: open ODB -> History/Field U3 on TIP')

print('[WBS41] done.')
