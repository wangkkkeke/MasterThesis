# -*- coding: utf-8 -*-
"""
Abaqus/CAE — Acceptance A large-deflection cantilever (T10 / C3D10 orphan mesh)
Match Prototype: nx=20, ny=2, nz=2, Fz=-80 N, alpha=120, T=0.5 s

Run on Abaqus PC:
  abaqus cae noGUI=build_cantilever_largedef_t10.py

Output:
  cantilever_largedef_t10.cae / .odb
  abaqus_largedef_t10_tip.csv
"""
from __future__ import print_function
import os
import sys

from abaqus import *
from abaqusConstants import *
import regionToolset
import mesh

L = 1.0
W = 0.01
H = 0.01
NX = 20
NY = 2
NZ = 2
E_MOD = 6.0e10
NU = 0.20
RHO = 2000.0
FZ = -80.0
T_RAMP = 0.001
DT = 1.0e-7
T_PERIOD = 0.5
DAMP_ALPHA = 120.0
JOB_NAME = 'cantilever_largedef_t10'
MODEL_NAME = 'Cantilever_LargeDef_T10'

EPI = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def resolve_workdir():
    if '__file__' in globals():
        return os.path.dirname(os.path.abspath(__file__))
    for arg in sys.argv:
        if arg.endswith('.py'):
            ap = os.path.abspath(arg)
            if os.path.isfile(ap):
                return os.path.dirname(ap)
    env = os.environ.get('LDT10_WORKDIR', '')
    if env and os.path.isdir(env):
        return os.path.abspath(env)
    for cand in ('E:\\', os.getcwd()):
        if cand and os.path.isfile(os.path.join(cand, 'build_cantilever_largedef_t10.py')):
            return os.path.abspath(cand)
    return os.path.abspath(os.getcwd())


def locate_odb(job_name):
    for d in (WORKDIR, os.getcwd()):
        p = os.path.join(d, job_name + '.odb')
        if os.path.isfile(p):
            return os.path.abspath(p)
    raise IOError('cannot find %s.odb' % job_name)


WORKDIR = resolve_workdir()
os.chdir(WORKDIR)
CSV_OUT = os.path.join(WORKDIR, 'abaqus_largedef_t10_tip.csv')
print('[LDT10] WORKDIR=%s' % WORKDIR)

if MODEL_NAME in mdb.models.keys():
    del mdb.models[MODEL_NAME]
model = mdb.Model(name=MODEL_NAME)


def node_index(ix, iy, iz, nxp, nyp):
    return ix + nxp * (iy + nyp * iz)


def build_t10_orphan_part(model_obj, nx, ny, nz, length, width, height):
    nxp, nyp, nzp = nx + 1, ny + 1, nz + 1
    dx = length / float(nx)
    dy = width / float(ny)
    dz = height / float(nz)
    n_corner = nxp * nyp * nzp
    n_tets = nx * ny * nz * 5

    part_obj = model_obj.Part(name='Beam', dimensionality=THREE_D,
                              type=DEFORMABLE_BODY)
    corner = {}
    for iz in range(nzp):
        for iy in range(nyp):
            for ix in range(nxp):
                nid = node_index(ix, iy, iz, nxp, nyp)
                x = dx * float(ix)
                y = dy * float(iy) - 0.5 * width
                z = dz * float(iz) - 0.5 * height
                corner[nid] = part_obj.Node(coordinates=(x, y, z), label=nid + 1)

    t4_cells = []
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
                    t4_cells.append((loc[a], loc[b], loc[c], loc[d]))

    edge_mid = {}
    next_label = n_corner + 1

    def midside(a, b):
        nonlocal next_label
        key = (min(a, b), max(a, b))
        if key in edge_mid:
            return edge_mid[key]
        xa, ya, za = corner[a].coordinates
        xb, yb, zb = corner[b].coordinates
        nd = part_obj.Node(coordinates=((xa + xb) * 0.5, (ya + yb) * 0.5,
                                         (za + zb) * 0.5),
                           label=next_label)
        edge_mid[key] = nd
        next_label += 1
        return nd

    elem_label = 1
    for a, b, c, d in t4_cells:
        verts = (corner[a], corner[b], corner[c], corner[d])
        mids = []
        for i, j in EPI:
            va = (a, b, c, d)[i]
            vb = (a, b, c, d)[j]
            mids.append(midside(va, vb))
        nodes10 = verts + tuple(mids)
        part_obj.Element(nodes=nodes10, elemShape=TET10, label=elem_label)
        elem_label += 1

    part_obj = part_obj.PartFromMesh(name='Beam', copySets=OFF)
    elem_type = mesh.ElemType(elemCode=C3D10M, elemLibrary=EXPLICIT)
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

    nn = len(part_obj.nodes)
    ne = len(part_obj.elements)
    et = part_obj.elements[0].type if ne else 'NONE'
    print('[LDT10] orphan T10 nodes=%d elements=%d type=%s (target corner=%d tets=%d)' %
          (nn, ne, et, n_corner, n_tets))
    if ne != n_tets:
        raise RuntimeError('element count mismatch %d != %d' % (ne, n_tets))
    return part_obj, tip_labels


mat = model.Material(name='SteelLike')
mat.Density(table=((RHO,),))
mat.Elastic(table=((E_MOD, NU),))
mat.Damping(alpha=DAMP_ALPHA, beta=0.0)
model.HomogeneousSolidSection(name='Sec1', material='SteelLike', thickness=None)

part, tip_labels_tuple = build_t10_orphan_part(model, NX, NY, NZ, L, W, H)
part.SectionAssignment(region=regionToolset.Region(elements=part.elements),
                       sectionName='Sec1')

a = model.rootAssembly
inst = a.Instance(name='Beam-1', part=part, dependent=ON)
a.regenerate()

model.ExplicitDynamicsStep(name='Step-1', previous='Initial', timePeriod=T_PERIOD,
                           improvedDtMethod=ON)
try:
    model.steps['Step-1'].setValues(fixedIncrement=DT)
except Exception:
    model.steps['Step-1'].setValues(maxIncrement=DT)
try:
    model.steps['Step-1'].setValues(quasiStatic=1.0)
except Exception:
    pass

model.TabularAmplitude(name='RAMP', timeSpan=STEP, smooth=SOLVER_DEFAULT,
                       data=((0.0, 0.0), (T_RAMP, 1.0), (T_PERIOD, 1.0)))

root_region = regionToolset.Region(nodes=inst.sets['ROOT'].nodes)
model.EncastreBC(name='FixedRoot', createStepName='Initial', region=root_region)

tip_region = regionToolset.Region(nodes=inst.sets['TIP'].nodes)
ntip = len(tip_labels_tuple)
try:
    model.ConcentratedForce(name='TipLoad', createStepName='Step-1',
                            region=tip_region, cf3=FZ, amplitude='RAMP',
                            distributionType=TOTAL_FORCE)
except Exception:
    model.ConcentratedForce(name='TipLoad', createStepName='Step-1',
                            region=tip_region, cf3=FZ / ntip, amplitude='RAMP',
                            distributionType=UNIFORM)

tip_labels = list(tip_labels_tuple)


def export_csv_from_odb(odb_path, csv_path, tip_node_labels):
    from odbAccess import openOdb

    odb = openOdb(path=odb_path, readOnly=True)
    step = odb.steps['Step-1']
    rows = []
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
    if rows:
        uz_min = min(r[3] for r in rows)
        t_at = rows[[r[3] for r in rows].index(uz_min)][0]
        print('[LDT10] frames=%d peak Uz=%.6e at t=%.4f final Uz=%.6e' %
              (len(rows), uz_min, t_at, rows[-1][3]))
    odb.close()


if JOB_NAME in mdb.jobs.keys():
    del mdb.jobs[JOB_NAME]
cae_path = os.path.join(WORKDIR, JOB_NAME + '.cae')
mdb.saveAs(pathName=cae_path)

job = mdb.Job(name=JOB_NAME, model=MODEL_NAME, type=ANALYSIS,
              explicitPrecision=SINGLE, nodalOutputPrecision=SINGLE,
              description='Acceptance A large-def T10 nx=20 ny=2 nz=2',
              parallelizationMethodExplicit=DOMAIN, numDomains=1,
              numCpus=1, scratch=WORKDIR)
print('[LDT10] submitting job ...')
job.submit(consistencyChecking=OFF)
job.waitForCompletion()
print('[LDT10] job status:', job.status)

try:
    export_csv_from_odb(locate_odb(JOB_NAME), CSV_OUT, tip_labels)
    print('[LDT10] CSV -> %s' % CSV_OUT)
except Exception as exc:
    print('[LDT10] CSV export failed:', exc)

print('[LDT10] copy CSV to repo: Result/F2_LargeDef/abaqus_ref/tip_history.csv')
print('[LDT10] done.')
