// Approximate sheet-metal analysis: thickness, flat pattern (unfold), blank size and mass.
// Works on a triangle mesh: unfolds each smooth skin of the sheet triangle-by-triangle (exact
// for planes and cylinders), then averages the two skins (neutral fibre, K = 0.5).
function analyzeSheet(meshes) {
  const best = pickSolid(meshes);
  if (!best) return { error: 'Không tìm thấy khối 3D đóng để tính.' };
  const m = best.mesh;
  const P = m.pos, I = m.idx, nt = I.length / 3;
  // bounding size for tolerances
  let mn = [1e30, 1e30, 1e30], mx = [-1e30, -1e30, -1e30];
  for (let i = 0; i < P.length; i += 3) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], P[i + k]); mx[k] = Math.max(mx[k], P[i + k]); }
  const diag = Math.hypot(mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2]) || 1;
  // weld vertices so triangles of neighbouring faces share ids
  const q = diag * 1e-5, map = new Map(), wid = new Int32Array(P.length / 3), W = [];
  for (let v = 0; v < P.length / 3; v++) {
    const key = Math.round(P[3 * v] / q) + ',' + Math.round(P[3 * v + 1] / q) + ',' + Math.round(P[3 * v + 2] / q);
    let id = map.get(key);
    if (id === undefined) { id = W.length / 3; map.set(key, id); W.push(P[3 * v], P[3 * v + 1], P[3 * v + 2]); }
    wid[v] = id;
  }
  const T = new Int32Array(nt * 3), N = new Float64Array(nt * 3), A = new Float64Array(nt), C = new Float64Array(nt * 3);
  for (let t = 0; t < nt; t++) {
    const a = wid[I[3 * t]], b = wid[I[3 * t + 1]], c = wid[I[3 * t + 2]];
    T[3 * t] = a; T[3 * t + 1] = b; T[3 * t + 2] = c;
    const ux = W[3 * b] - W[3 * a], uy = W[3 * b + 1] - W[3 * a + 1], uz = W[3 * b + 2] - W[3 * a + 2];
    const vx = W[3 * c] - W[3 * a], vy = W[3 * c + 1] - W[3 * a + 1], vz = W[3 * c + 2] - W[3 * a + 2];
    let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    const l = Math.hypot(nx, ny, nz); A[t] = l / 2;
    if (l > 0) { nx /= l; ny /= l; nz /= l; }
    N[3 * t] = nx; N[3 * t + 1] = ny; N[3 * t + 2] = nz;
    for (let k = 0; k < 3; k++) C[3 * t + k] = (W[3 * a + k] + W[3 * b + k] + W[3 * c + k]) / 3;
  }
  // edge -> triangles
  const E = new Map();
  const ek = (a, b) => a < b ? a * 4194304 + b : b * 4194304 + a;
  for (let t = 0; t < nt; t++) for (let e = 0; e < 3; e++) {
    const k = ek(T[3 * t + e], T[3 * t + (e + 1) % 3]);
    const l = E.get(k); if (l) l.push(t); else E.set(k, [t]);
  }
  // seed: largest planar B-rep face (fall back to largest triangle region)
  let seedTris = null, bestArea = 0;
  const faces = m.faces && m.faces.length ? m.faces : [{ first: 0, last: nt - 1 }];
  for (const f of faces) {
    let area = 0, planar = true; const t0 = f.first;
    for (let t = f.first; t <= f.last; t++) {
      area += A[t];
      if (N[3 * t] * N[3 * t0] + N[3 * t + 1] * N[3 * t0 + 1] + N[3 * t + 2] * N[3 * t0 + 2] < 0.9995) { planar = false; break; }
    }
    if (planar && area > bestArea) { bestArea = area; seedTris = f; }
  }
  if (!seedTris) return { error: 'Không tìm thấy mặt phẳng lớn: chi tiết này có vẻ không phải chi tiết tấm.' };
  // thickness: shoot rays from the seed face inwards, take the median hit distance
  const seed = seedTris.first, n0 = [N[3 * seed], N[3 * seed + 1], N[3 * seed + 2]];
  const samples = [];
  const step = Math.max(1, Math.floor((seedTris.last - seedTris.first + 1) / 15));
  for (let t = seedTris.first; t <= seedTris.last && samples.length < 15; t += step) {
    const o = [C[3 * t], C[3 * t + 1], C[3 * t + 2]], d = [-n0[0], -n0[1], -n0[2]];
    let hit = Infinity, hitTri = -1;
    for (let s = 0; s < nt; s++) {
      if (N[3 * s] * n0[0] + N[3 * s + 1] * n0[1] + N[3 * s + 2] * n0[2] > -0.99) continue;
      const r = rayTri(o, d, W, T[3 * s], T[3 * s + 1], T[3 * s + 2]);
      if (r > diag * 1e-6 && r < hit) { hit = r; hitTri = s; }
    }
    if (hitTri >= 0) samples.push([hit, hitTri]);
  }
  if (!samples.length) return { error: 'Không đo được độ dày: không thấy mặt đối diện song song.' };
  samples.sort((x, y) => x[0] - y[0]);
  const [thk, oppSeed] = samples[Math.floor(samples.length / 2)];
  if (thk > diag * 0.25) return { error: 'Chi tiết quá dày so với kích thước: có vẻ không phải chi tiết tấm.', thickness: thk };
  // unfold both skins
  const cosLim = Math.cos(50 * Math.PI / 180);
  const s1 = unfold(seed, T, N, W, E, ek, nt, cosLim);
  const s2 = unfold(oppSeed, T, N, W, E, ek, nt, cosLim);
  const r1 = minRect(s1.pts), r2 = minRect(s2.pts);
  const L = (r1.L + r2.L) / 2, Wd = (r1.W + r2.W) / 2;
  // volume of the solid (divergence theorem) for the mass
  let vol = 0;
  for (let t = 0; t < nt; t++) {
    const a = 3 * T[3 * t], b = 3 * T[3 * t + 1], c = 3 * T[3 * t + 2];
    vol += (W[a] * (W[b + 1] * W[c + 2] - W[b + 2] * W[c + 1]) - W[a + 1] * (W[b] * W[c + 2] - W[b + 2] * W[c]) + W[a + 2] * (W[b] * W[c + 1] - W[b + 1] * W[c])) / 6;
  }
  vol = Math.abs(vol);
  const skinArea = (s1.area + s2.area) / 2;
  return { thickness: thk, L: Math.max(L, Wd), W: Math.min(L, Wd), area: skinArea, volume: vol, outline: s1, rect: r1, name: best.name, solids: best.count, covered: (s1.area + s2.area) };
}

function pickSolid(meshes) {
  let best = null, bv = 0;
  for (const m of meshes) {
    let v = 0; const P = m.pos, I = m.idx;
    for (let i = 0; i < I.length; i += 3) {
      const a = 3 * I[i], b = 3 * I[i + 1], c = 3 * I[i + 2];
      v += (P[a] * (P[b + 1] * P[c + 2] - P[b + 2] * P[c + 1]) - P[a + 1] * (P[b] * P[c + 2] - P[b + 2] * P[c]) + P[a + 2] * (P[b] * P[c + 1] - P[b + 1] * P[c])) / 6;
    }
    if (Math.abs(v) > bv) { bv = Math.abs(v); best = m; }
  }
  return best && { mesh: best, name: best.name, count: meshes.length };
}

function rayTri(o, d, W, a, b, c) {
  const ax = W[3 * a], ay = W[3 * a + 1], az = W[3 * a + 2];
  const e1x = W[3 * b] - ax, e1y = W[3 * b + 1] - ay, e1z = W[3 * b + 2] - az;
  const e2x = W[3 * c] - ax, e2y = W[3 * c + 1] - ay, e2z = W[3 * c + 2] - az;
  const px = d[1] * e2z - d[2] * e2y, py = d[2] * e2x - d[0] * e2z, pz = d[0] * e2y - d[1] * e2x;
  const det = e1x * px + e1y * py + e1z * pz;
  if (Math.abs(det) < 1e-12) return -1;
  const inv = 1 / det, tx = o[0] - ax, ty = o[1] - ay, tz = o[2] - az;
  const u = (tx * px + ty * py + tz * pz) * inv; if (u < -1e-9 || u > 1 + 1e-9) return -1;
  const qx = ty * e1z - tz * e1y, qy = tz * e1x - tx * e1z, qz = tx * e1y - ty * e1x;
  const v = (d[0] * qx + d[1] * qy + d[2] * qz) * inv; if (v < -1e-9 || u + v > 1 + 1e-9) return -1;
  return (e2x * qx + e2y * qy + e2z * qz) * inv;
}

// Unfold the smooth region around triangle `seed` into the plane, one triangle at a time.
function unfold(seed, T, N, W, E, ek, nt, cosLim) {
  const done = new Uint8Array(nt), pos = new Map(); // per triangle: [[x,y] x3]
  const d3 = (i, j) => Math.hypot(W[3 * i] - W[3 * j], W[3 * i + 1] - W[3 * j + 1], W[3 * i + 2] - W[3 * j + 2]);
  const a = T[3 * seed], b = T[3 * seed + 1], c = T[3 * seed + 2];
  const lab = d3(a, b);
  pos.set(seed, [[0, 0], [lab, 0], place([0, 0], [lab, 0], d3(a, c), d3(b, c), 1)]);
  done[seed] = 1;
  const queue = [seed], tris = [], pts = [];
  let area = 0;
  while (queue.length) {
    const t = queue.pop(), p = pos.get(t);
    tris.push(p); for (const x of p) pts.push(x);
    area += Math.abs((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1])) / 2;
    for (let e = 0; e < 3; e++) {
      const u = T[3 * t + e], v = T[3 * t + (e + 1) % 3], wOld = p[(e + 2) % 3];
      const list = E.get(ek(u, v)); if (!list) continue;
      for (const s of list) {
        if (done[s]) continue;
        if (N[3 * s] * N[3 * t] + N[3 * s + 1] * N[3 * t + 1] + N[3 * s + 2] * N[3 * t + 2] < cosLim) continue;
        const iu = [0, 1, 2].find((k) => T[3 * s + k] === u), iv = [0, 1, 2].find((k) => T[3 * s + k] === v);
        if (iu === undefined || iv === undefined) continue;
        const iw = 3 - iu - iv, w = T[3 * s + iw];
        const pu = p[e], pv = p[(e + 1) % 3];
        // side of the old third vertex; put the new one on the other side
        const side = Math.sign((pv[0] - pu[0]) * (wOld[1] - pu[1]) - (pv[1] - pu[1]) * (wOld[0] - pu[0])) || 1;
        const pw = place(pu, pv, d3(u, w), d3(v, w), -side);
        const np = []; np[iu] = pu; np[iv] = pv; np[iw] = pw;
        pos.set(s, np); done[s] = 1; queue.push(s);
      }
    }
  }
  return { tris, pts, area };
}

// point at distances du from pu and dv from pv, on the given side of pu->pv
function place(pu, pv, du, dv, side) {
  const dx = pv[0] - pu[0], dy = pv[1] - pu[1], L = Math.hypot(dx, dy) || 1e-12;
  const x = (du * du - dv * dv + L * L) / (2 * L), h = Math.sqrt(Math.max(du * du - x * x, 0));
  const ex = dx / L, ey = dy / L;
  return [pu[0] + ex * x - ey * h * side, pu[1] + ey * x + ex * h * side];
}

// minimum-area bounding rectangle of a point set (rotating the convex hull's edges)
function minRect(pts) {
  const h = hull(pts);
  let best = { area: Infinity, L: 0, W: 0, ang: 0 };
  for (let i = 0; i < h.length; i++) {
    const p = h[i], q = h[(i + 1) % h.length];
    const ang = Math.atan2(q[1] - p[1], q[0] - p[0]), c = Math.cos(-ang), s = Math.sin(-ang);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const r of h) { const x = r[0] * c - r[1] * s, y = r[0] * s + r[1] * c; x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
    const area = (x1 - x0) * (y1 - y0);
    if (area < best.area) best = { area, L: Math.max(x1 - x0, y1 - y0), W: Math.min(x1 - x0, y1 - y0), ang: (x1 - x0 >= y1 - y0) ? -ang : -ang + Math.PI / 2 };
  }
  return best;
}
function hull(pts) {
  const p = pts.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  if (p.length < 3) return p;
  const cr = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
  const lo = [], up = [];
  for (const x of p) { while (lo.length >= 2 && cr(lo[lo.length - 2], lo[lo.length - 1], x) <= 0) lo.pop(); lo.push(x); }
  for (let i = p.length - 1; i >= 0; i--) { const x = p[i]; while (up.length >= 2 && cr(up[up.length - 2], up[up.length - 1], x) <= 0) up.pop(); up.push(x); }
  up.pop(); lo.pop(); return lo.concat(up);
}
if (typeof module !== 'undefined') module.exports = { analyzeSheet };
