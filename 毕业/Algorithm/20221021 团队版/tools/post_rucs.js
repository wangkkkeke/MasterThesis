// 随机排布单轴压缩后处理（Node 版，与 tools/post_dem_rucs.py 约定完全一致）
// 用法: node tools/post_rucs.js <stem>
//   R=0.0028, GAP=2e-5; H = yrange + 2R; A = (xrange+2R)*(zrange+2R)
//   u = max(-Uy_top - GAP, 0); sig = |Fy_top|/A; eps = u/H
//   E: 20~70% 峰值区间线性拟合（带截距）
const fs = require('fs');
const path = require('path');
const ROOT = path.resolve(__dirname, '..');
const R = 0.0028, GAP = 2e-5;

const stem = process.argv[2];
const out = path.join(ROOT, 'out-' + stem);

function readPoints(file) {
  const lines = fs.readFileSync(file, 'utf8').split(/\r?\n/);
  const i = lines.findIndex(l => l.startsWith('POINTS'));
  const n = parseInt(lines[i].split(/\s+/)[1], 10);
  let v = [];
  for (let k = i + 1; k < lines.length && v.length < 3 * n; k++)
    v = v.concat(lines[k].trim().split(/\s+/).filter(x => x.length));
  const p = new Array(n);
  for (let k = 0; k < n; k++) p[k] = [+v[3 * k], +v[3 * k + 1], +v[3 * k + 2]];
  return p;
}
function bbox(p) {
  const mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (const q of p) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], q[k]); mx[k] = Math.max(mx[k], q[k]); }
  return { mn, mx };
}
function monitor(tag) {
  const rows = fs.readFileSync(path.join(out, 'zMonitor-Node-' + tag + '.csv'), 'utf8').split(/\r?\n/);
  const res = [];
  for (const l of rows.slice(1)) {
    const c = l.split(',').map(x => x.trim());
    if (c.length < 18 || !/^\d+$/.test(c[0])) continue;
    res.push([parseInt(c[0], 10), parseFloat(c[4]), parseFloat(c[16])]);   // step, Uy, Fy
  }
  return res;
}
function fit(x_, y_) {                       // 带截距最小二乘，返回 [slope, intercept]
  const n = x_.length;
  const mx = x_.reduce((a, b) => a + b, 0) / n, my = y_.reduce((a, b) => a + b, 0) / n;
  let sxx = 0, sxy = 0;
  for (let i = 0; i < n; i++) { sxx += (x_[i] - mx) ** 2; sxy += (x_[i] - mx) * (y_[i] - my); }
  return [sxy / sxx, my - (sxy / sxx) * mx];
}

const pfiles = fs.readdirSync(out)
  .filter(f => new RegExp('^' + stem + '-dem-particles-\\d+\\.vtk$').test(f))
  .map(f => ({ n: parseInt(f.match(/particles-(\d+)\.vtk$/)[1], 10), f: path.join(out, f) }))
  .sort((a, b) => a.n - b.n);
const p0 = readPoints(pfiles[0].f);
const b0 = bbox(p0);
const H = b0.mx[1] - b0.mn[1] + 2 * R;
const A = (b0.mx[0] - b0.mn[0] + 2 * R) * (b0.mx[2] - b0.mn[2] + 2 * R);
const Vs = p0.length * 4 / 3 * Math.PI * R ** 3;

console.log('='.repeat(78));
console.log('UCS 后处理 | stem = ' + stem);
console.log('='.repeat(78));
console.log(`N=${p0.length}  H=${(H * 1000).toFixed(2)} mm  A=${(A * 1e4).toFixed(2)} cm^2  ` +
            `H/d=${(H / (2 * R)).toFixed(1)}  固相率=${(Vs / (A * H)).toFixed(4)}`);

const top = monitor('plate_top'), bot = monitor('plate_bot');
const bmap = new Map(bot.map(r => [r[0], r[2]]));
const rows = top.map(([s, uy, fy]) => {
  const u = Math.max(-uy - GAP, 0);
  return { step: s, uy, u, P: Math.abs(fy), Pb: Math.abs(bmap.get(s) || 0), sig: Math.abs(fy) / A, eps: u / H };
}).filter(r => r.step > 1);

console.log('\n' + 'step'.padStart(7) + ' ' + 'u(mm)'.padStart(9) + ' ' + 'eps(%)'.padStart(9) + ' ' +
            'Ftop(N)'.padStart(12) + ' ' + 'Fbot(N)'.padStart(12) + ' ' + 'sigma(MPa)'.padStart(12));
const every = Math.max(1, Math.floor(rows.length / 20));
rows.forEach((r, i) => {
  if (i % every === 0 || i === rows.length - 1)
    console.log(String(r.step).padStart(7) + ' ' + (r.u * 1e3).toFixed(5).padStart(9) + ' ' +
                (r.eps * 100).toFixed(4).padStart(9) + ' ' + r.P.toFixed(1).padStart(12) + ' ' +
                r.Pb.toFixed(1).padStart(12) + ' ' + (r.sig / 1e6).toFixed(4).padStart(12));
});

let maxDiff = 0, ip = 0;
rows.forEach((r, i) => { const d = Math.abs(r.P - r.Pb); if (d > maxDiff) maxDiff = d; if (r.sig > rows[ip].sig) ip = i; });
console.log(`\n压板一致性: max |Ftop|-|Fbot| = ${maxDiff.toFixed(1)} N  (占当前最大力 ${(maxDiff / rows[ip].P * 100).toFixed(2)}%)`);
console.log(`当前最大: sigma = ${(rows[ip].sig / 1e6).toFixed(3)} MPa @ step ${rows[ip].step} ` +
            `(eps ${(rows[ip].eps * 100).toFixed(4)}%, u ${(rows[ip].u * 1e3).toFixed(4)} mm)`);
console.log('注意: 曲线末端仍在上升 => 该值只是峰值下界，不是 sigma_c。');

function Eover(lo, hi, label) {
  const sel = rows.filter(r => r.P >= lo * rows[ip].P && r.P <= hi * rows[ip].P && r.u > 0);
  if (sel.length < 4) { console.log(`  ${label}: 样本不足 (n=${sel.length})`); return; }
  const [s, c] = fit(sel.map(r => r.eps), sel.map(r => r.sig));
  console.log(`  ${label}: E = ${(s / 1e9).toFixed(3)} GPa  (n=${sel.length}, 截距 ${(c / 1e6).toFixed(3)} MPa, ` +
              `eps ${(sel[0].eps * 100).toFixed(4)}~${(sel[sel.length - 1].eps * 100).toFixed(4)}%)`);
}
console.log('\n杨氏模量拟合（以"当前最大力"为参考，随峰后确认需重算）:');
Eover(0.2, 0.7, '20-70% (统一口径)');
Eover(0.3, 0.8, '30-80%          ');
Eover(0.5, 1.0, '50-100%         ');

// 侧向应变与泊松比
console.log('\n' + 'step'.padStart(7) + ' ' + 'eps_x(%)'.padStart(10) + ' ' + 'eps_z(%)'.padStart(10) + ' ' +
            'eps_y(%)'.padStart(10) + ' ' + 'nu'.padStart(8));
const span0 = [b0.mx[0] - b0.mn[0], b0.mx[1] - b0.mn[1], b0.mx[2] - b0.mn[2]];
const ev = Math.max(1, Math.floor(pfiles.length / 14));
pfiles.forEach(({ n, f }, i) => {
  if (i % ev !== 0 && i !== pfiles.length - 1) return;
  const b = bbox(readPoints(f));
  const s = [b.mx[0] - b.mn[0], b.mx[1] - b.mn[1], b.mx[2] - b.mn[2]];
  const ex = s[0] / span0[0] - 1, ez = s[2] / span0[2] - 1, ey = -(s[1] / span0[1] - 1);
  const nu = Math.abs(ey) > 1e-7 ? -(ex + ez) / 2 / ey : NaN;
  console.log(String(n).padStart(7) + ' ' + (ex * 100).toFixed(4).padStart(10) + ' ' +
              (ez * 100).toFixed(4).padStart(10) + ' ' + (ey * 100).toFixed(4).padStart(10) + ' ' +
              (Number.isNaN(nu) ? 'n/a' : nu.toFixed(3)).padStart(8));
});

// 断键
const bf = fs.readdirSync(out)
  .filter(f => new RegExp('^' + stem + '-dem-bonds-\\d+\\.vtk$').test(f))
  .map(f => ({ n: parseInt(f.match(/bonds-(\d+)\.vtk$/)[1], 10), f: path.join(out, f) }))
  .sort((a, b) => a.n - b.n);
const hist = [];
for (const { n, f } of bf) {
  const lines = fs.readFileSync(f, 'utf8').split(/\r?\n/);
  const ic = lines.findIndex(l => l.startsWith('CELL_DATA'));
  const nl = parseInt(lines[ic].split(/\s+/)[1], 10);
  const k = lines.findIndex(l => l.startsWith('SCALARS broken'));
  let v = [];
  for (let j = k + 2; j < lines.length && v.length < nl; j++) v = v.concat(lines[j].trim().split(/\s+/).filter(x => x.length));
  hist.push([n, v.slice(0, nl).reduce((s, x) => s + Number(x), 0)]);
}
console.log('\n断键演化:', hist.filter(h => h[1]).map(h => `${h[0]}:${h[1]}`).join(' ') || 'NONE');
console.log('');
