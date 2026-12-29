// 同一应变窗口下的切线模量对比（排除"拟合窗口不同"造成的假象）
// 用法: node tools/E_window.js <stemA> <stemB> <eps_lo_frac> <eps_hi_frac>
//   eps 用小数，如 0.0002 0.0013 表示 0.02%~0.13%
const fs = require('fs');
const path = require('path');
const ROOT = path.resolve(__dirname, '..');
const R = 0.0028, GAP = 2e-5;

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
function monitor(stem, tag) {
  const rows = fs.readFileSync(path.join(ROOT, 'out-' + stem, 'zMonitor-Node-' + tag + '.csv'), 'utf8').split(/\r?\n/);
  const res = [];
  for (const l of rows.slice(1)) {
    const c = l.split(',').map(x => x.trim());
    if (c.length < 18 || !/^\d+$/.test(c[0])) continue;
    res.push([parseInt(c[0], 10), parseFloat(c[4]), parseFloat(c[16])]);
  }
  return res;
}
function fit(x_, y_) {
  const n = x_.length;
  const mx = x_.reduce((a, b) => a + b, 0) / n, my = y_.reduce((a, b) => a + b, 0) / n;
  let sxx = 0, sxy = 0;
  for (let i = 0; i < n; i++) { sxx += (x_[i] - mx) ** 2; sxy += (x_[i] - mx) * (y_[i] - my); }
  return [sxy / sxx, my - (sxy / sxx) * mx];
}
function series(stem) {
  const pf = path.join(ROOT, 'out-' + stem, stem + '-dem-particles-1.vtk');
  const p0 = readPoints(pf);
  const mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (const q of p0) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], q[k]); mx[k] = Math.max(mx[k], q[k]); }
  const H = mx[1] - mn[1] + 2 * R;
  const A = (mx[0] - mn[0] + 2 * R) * (mx[2] - mn[2] + 2 * R);
  return monitor(stem, 'plate_top')
    .map(([s, uy, fy]) => ({ step: s, eps: Math.max(-uy - GAP, 0) / H, sig: Math.abs(fy) / A }))
    .filter(r => r.step > 1 && r.eps > 0);
}

const [A, B, lo, hi] = [process.argv[2], process.argv[3], parseFloat(process.argv[4]), parseFloat(process.argv[5])];
console.log(`应变窗口: eps = ${(lo * 100).toFixed(4)}% ~ ${(hi * 100).toFixed(4)}%\n`);
console.log('stem'.padEnd(24) + 'n'.padStart(6) + 'E(GPa)'.padStart(11) + '截距(MPa)'.padStart(12) +
            'eps区间(%)'.padStart(20) + 'sigma区间(MPa)'.padStart(20));
const res = {};
for (const s of [A, B]) {
  const rows = series(s).filter(r => r.eps >= lo && r.eps <= hi);
  if (rows.length < 4) { console.log(s.padEnd(24) + String(rows.length).padStart(6) + '   样本不足'); res[s] = NaN; continue; }
  const [k, c] = fit(rows.map(r => r.eps), rows.map(r => r.sig));
  res[s] = k;
  console.log(s.padEnd(24) + String(rows.length).padStart(6) + (k / 1e9).toFixed(3).padStart(11) +
              (c / 1e6).toFixed(3).padStart(12) +
              `${(rows[0].eps * 100).toFixed(4)}~${(rows[rows.length - 1].eps * 100).toFixed(4)}`.padStart(20) +
              `${(rows[0].sig / 1e6).toFixed(3)}~${(rows[rows.length - 1].sig / 1e6).toFixed(3)}`.padStart(20));
}
if (res[A] && res[B]) console.log(`\n模量比 E(${A}) / E(${B}) = ${(res[A] / res[B]).toFixed(3)}`);
console.log('');
