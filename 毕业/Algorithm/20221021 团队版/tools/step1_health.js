// Step 1 健康检查：随机 UCS 短程运行的健康度量化（Python 被环境阻断时的替代实现）
// 用法: node tools/step1_health.js <stem> <logfile> [v_load]
const fs = require('fs');
const path = require('path');

const ROOT = path.resolve(__dirname, '..');
const stem = process.argv[2];
const logName = process.argv[3];
const V_LOAD = process.argv[4] ? parseFloat(process.argv[4]) : 0.025;
const outDir = path.join(ROOT, 'out-' + stem);
const log = fs.readFileSync(path.join(ROOT, logName), 'utf8');

const bar = '='.repeat(80);
console.log(bar);
console.log('Step 1 健康检查  |  stem = ' + stem);
console.log(bar);

/* ---------- 1. 退出状态 / 求解器参数回显 ---------- */
const okAll = log.includes('all-完成') || log.includes('all-');
console.log('\n[1] 退出状态: ' + (log.includes('all-完成') ? '正常完成 (读到 all-完成!)' : '未见正常完成标志'));

function firstNum(re, label) {
  const m = log.match(re);
  if (m) console.log('    ' + label + ': ' + m[1]);
}
firstNum(/Memory usage:\s*([\d.]+) MB/, '初始化内存(MB)');
firstNum(/kn=([\d.eE+-]+)/, 'kn');
firstNum(/kt=([\d.eE+-]+)/, 'kt');
firstNum(/cfl=([\d.]+), dtdem=([\d.]+)/, 'cfl / dtdem');
firstNum(/cores used by MultiFracS:\s*(\d+)/, 'OMP 线程数');
firstNum(/颗粒\s*(\d+), 颗粒粘结\s*(\d+)/, '显式颗粒 / 颗粒粘结');

const mCfl = log.match(/=\s*([\d.eE+-]+)\s*s\s*\(cfl=/);
console.log('    DEM CFL 子步长(s): ' + (mCfl ? mCfl[1] : 'N/A'));

const inp = fs.readFileSync(path.join(ROOT, stem + '.inp'), 'utf8').split(/\r?\n/);
let dt = NaN, nstep = 0, outFreq = NaN;
for (let i = 0; i < inp.length; i++) {
  const s = inp[i].trim();
  if (s.startsWith('*TimeStepSize')) dt = parseFloat(inp[i + 1].split(',')[7]);
  if (s.startsWith('*OutResultFileFrequency')) outFreq = parseFloat(inp[i + 1].split(',')[0]);
  if (s.startsWith('*step')) nstep = parseInt(s.split(/\s+/)[1], 10);
}
console.log('    主时间步 dt(s) = ' + dt.toExponential(3) +
            '   输出频率 = ' + outFreq + '   设定步数 = ' + nstep);

/* ---------- 2. avSphV 序列 ---------- */
const steps = [...log.matchAll(/^step:\s+(\d+)/gm)].map(m => parseInt(m[1], 10));
const sphv = [...log.matchAll(/avSphV:\s+([\d.eE+-]+)/g)].map(m => parseFloat(m[1]));
console.log('\n[2] avSphV 序列（平均颗粒速度）');
console.log('    ' + 'step'.padStart(7) + ' ' + 'avSphV(m/s)'.padStart(14) + ' ' + '/v_load'.padStart(9));
steps.forEach((s, i) => {
  if (sphv[i] === undefined) return;
  console.log('    ' + String(s).padStart(7) + ' ' + sphv[i].toExponential(5).padStart(14) +
              ' ' + (sphv[i] / V_LOAD).toFixed(3).padStart(9));
});

/* ---------- 工具：最小二乘（4 参数，正规方程 + 高斯消元） ---------- */
// 单 RHS 最小二乘：X 为 n×4 设计矩阵，y 为 n 维观测，返回 4 维权向量
function lstsq(X, y) {
  const p = 4, M = [];
  for (let i = 0; i < p; i++) M.push(new Array(p + 1).fill(0));
  for (let i = 0; i < p; i++) {
    for (let j = 0; j < p; j++) {
      let s = 0;
      for (let r = 0; r < X.length; r++) s += X[r][i] * X[r][j];
      M[i][j] = s;
    }
    let t = 0;
    for (let r = 0; r < X.length; r++) t += X[r][i] * y[r];
    M[i][p] = t;
  }
  for (let c = 0; c < p; c++) {
    let piv = c;
    for (let r = c + 1; r < p; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
    [M[c], M[piv]] = [M[piv], M[c]];
    const d = M[c][c];
    if (Math.abs(d) < 1e-300) continue;
    for (let j = 0; j <= p; j++) M[c][j] /= d;
    for (let r = 0; r < p; r++) {
      if (r === c) continue;
      const f = M[r][c];
      if (f === 0) continue;
      for (let j = 0; j <= p; j++) M[r][j] -= f * M[c][j];
    }
  }
  return M.map(row => row[p]);
}
function lstsq4(X, Y) {                    // 返回 G，G[k] 为第 k 个速度分量的 4 权向量
  return [0, 1, 2].map(k => lstsq(X, Y.map(row => row[k])));
}

/* ---------- 读取 VTK ---------- */
function readPoints(file) {
  const lines = fs.readFileSync(file, 'utf8').split(/\r?\n/);
  const i = lines.findIndex(l => l.startsWith('POINTS'));
  const n = parseInt(lines[i].split(/\s+/)[1], 10);
  let vals = [];
  for (let k = i + 1; k < lines.length && vals.length < 3 * n; k++) {
    vals = vals.concat(lines[k].trim().split(/\s+/).filter(x => x.length));
  }
  const pts = new Array(n);
  for (let k = 0; k < n; k++) pts[k] = [+vals[3 * k], +vals[3 * k + 1], +vals[3 * k + 2]];
  return pts;
}
function readBonds(file) {
  const lines = fs.readFileSync(file, 'utf8').split(/\r?\n/);
  const ic = lines.findIndex(l => l.startsWith('CELL_DATA'));
  const nl = parseInt(lines[ic].split(/\s+/)[1], 10);
  const grab = (name) => {
    const k = lines.findIndex(l => l.startsWith('SCALARS ' + name));
    let v = [];
    for (let j = k + 2; j < lines.length && v.length < nl; j++) {
      v = v.concat(lines[j].trim().split(/\s+/).filter(x => x.length));
    }
    return v.slice(0, nl).map(Number);
  };
  return { broken: grab('broken'), fn: grab('normal_force') };
}

/* ---------- 3. 压板反力 ---------- */
console.log('\n[3] 压板反力 Fy (N)');
const monStat = {};
for (const tag of ['plate_top', 'plate_bot']) {
  const rows = fs.readFileSync(path.join(outDir, 'zMonitor-Node-' + tag + '.csv'), 'utf8').split(/\r?\n/);
  const map = new Map();
  for (const l of rows.slice(1)) {
    const c = l.split(',').map(x => x.trim());
    if (c.length < 18 || !/^\d+$/.test(c[0])) continue;
    map.set(parseInt(c[0], 10), { uy: parseFloat(c[4]), fy: parseFloat(c[16]) });
  }
  monStat[tag] = map;
}
const keys = [...monStat.plate_top.keys()].filter(k => monStat.plate_bot.has(k)).sort((a, b) => a - b);
console.log('    ' + 'step'.padStart(7) + ' ' + 'Uy_top(mm)'.padStart(12) + ' ' +
            'Fy_top(N)'.padStart(13) + ' ' + 'Fy_bot(N)'.padStart(13) + ' ' + '|top+bot|'.padStart(12));
let maxDiff = 0, maxDiffStep = 0, showEvery = Math.max(1, Math.floor(keys.length / 12));
keys.forEach((k, i) => {
  const t = monStat.plate_top.get(k), b = monStat.plate_bot.get(k);
  const d = Math.abs(t.fy + b.fy);
  if (d > maxDiff) { maxDiff = d; maxDiffStep = k; }
  if (i % showEvery === 0 || i === keys.length - 1) {
    console.log('    ' + String(k).padStart(7) + ' ' + (t.uy * 1e3).toFixed(5).padStart(12) + ' ' +
                t.fy.toExponential(4).padStart(13) + ' ' + b.fy.toExponential(4).padStart(13) + ' ' +
                d.toExponential(4).padStart(12));
  }
});
console.log('    -> |Fy_top + Fy_bot| 最大值 = ' + maxDiff.toExponential(4) + ' N  @ step ' + maxDiffStep);

/* ---------- 4. 颗粒场健康度 ---------- */
const files = fs.readdirSync(outDir)
  .filter(f => new RegExp('^' + stem + '-dem-particles-\\d+\\.vtk$').test(f))
  .map(f => ({ n: parseInt(f.match(/particles-(\d+)\.vtk$/)[1], 10), f: path.join(outDir, f) }))
  .sort((a, b) => a.n - b.n);
console.log('\n[4] 颗粒场健康度（帧数 ' + files.length + '）');
console.log('    ' + 'frame'.padStart(7) + ' ' + 'NaN'.padStart(4) + ' ' + 'Inf'.padStart(4) + ' ' +
            'V_CM(m/s)'.padStart(12) + ' ' + 'Vcm/v'.padStart(8) + ' ' +
            'Vrel_rms'.padStart(11) + ' ' + 'Vrel/v'.padStart(8) + ' ' + 'max|v|'.padStart(11));
let prev = null, prevN = null;
for (const { n, f } of files) {
  const q = readPoints(f);
  let nan = 0, inf = 0;
  for (const p of q) for (const x of p) { if (Number.isNaN(x)) nan++; else if (!Number.isFinite(x)) inf++; }
  let line = '    ' + String(n).padStart(7) + ' ' + String(nan).padStart(4) + ' ' + String(inf).padStart(4);
  if (prev) {
    const dtn = (n - prevN) * dt, N = q.length;
    const v = q.map((p, i) => [(p[0] - prev[i][0]) / dtn, (p[1] - prev[i][1]) / dtn, (p[2] - prev[i][2]) / dtn]);
    const cm = [0, 0, 0];
    for (const a of v) for (let k = 0; k < 3; k++) cm[k] += a[k] / N;
    const vcm = Math.hypot(cm[0], cm[1], cm[2]);
    const Xc = [0, 0, 0];
    for (const p of prev) for (let k = 0; k < 3; k++) Xc[k] += p[k] / N;
    const X = prev.map(p => [p[0] - Xc[0], p[1] - Xc[1], p[2] - Xc[2], 1]);
    const G = lstsq4(X, v);
    let acc = 0, mx = 0;
    for (let i = 0; i < N; i++) {
      const pred = [0, 1, 2].map(k => X[i][0] * G[k][0] + X[i][1] * G[k][1] + X[i][2] * G[k][2] + G[k][3]);
      acc += (v[i][0] - pred[0]) ** 2 + (v[i][1] - pred[1]) ** 2 + (v[i][2] - pred[2]) ** 2;
      mx = Math.max(mx, Math.abs(v[i][0]), Math.abs(v[i][1]), Math.abs(v[i][2]));
    }
    const vrel = Math.sqrt(acc / N);
    line += ' ' + vcm.toExponential(4).padStart(12) + ' ' + (vcm / V_LOAD).toFixed(3).padStart(8) +
            ' ' + vrel.toExponential(4).padStart(11) + ' ' + (vrel / V_LOAD).toFixed(3).padStart(8) +
            ' ' + mx.toExponential(4).padStart(11);
  }
  console.log(line);
  prev = q; prevN = n;
}

/* ---------- 5. 键统计 ---------- */
console.log('\n[5] 粘结键统计');
console.log('    ' + 'frame'.padStart(7) + ' ' + 'nbond'.padStart(7) + ' ' + 'broken'.padStart(7) + ' ' +
            'Fn_max(N)'.padStart(13) + ' ' + 'Fn_min(N)'.padStart(13) + ' ' + '|Fn|_mean'.padStart(12));
const bondFiles = fs.readdirSync(outDir)
  .filter(f => new RegExp('^' + stem + '-dem-bonds-\\d+\\.vtk$').test(f))
  .map(f => ({ n: parseInt(f.match(/bonds-(\d+)\.vtk$/)[1], 10), f: path.join(outDir, f) }))
  .sort((a, b) => a.n - b.n);
for (const { n, f } of bondFiles) {
  const { broken, fn } = readBonds(f);
  let mx = -Infinity, mn = Infinity, sm = 0, nb = 0;
  for (const x of fn) { mx = Math.max(mx, x); mn = Math.min(mn, x); sm += Math.abs(x); }
  for (const b of broken) nb += b;
  console.log('    ' + String(n).padStart(7) + ' ' + String(broken.length).padStart(7) + ' ' +
              String(nb).padStart(7) + ' ' + mx.toExponential(4).padStart(13) + ' ' +
              mn.toExponential(4).padStart(13) + ' ' + (sm / fn.length).toExponential(4).padStart(12));
}
console.log('');
