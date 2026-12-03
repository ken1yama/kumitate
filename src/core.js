/* Kumitate core: data model, geometry editing, file I/O, point-group analysis.
   Pure logic (no DOM) so it can be tested with Node. */
const Core = (() => {
  'use strict';
  const D = (typeof MBDATA !== 'undefined') ? MBDATA : require('../gen/data.json');

  // ---------- elements ----------
  const ELEM = D.elements.map((e, z) => ({ z, sym: e[0], mass: e[1], rcov: e[2], color: e[3] }));
  const BYSYM = {};
  ELEM.forEach(e => { BYSYM[e.sym.toLowerCase()] = e; });
  // ghost atom (Gaussian "Bq"): no nucleus, no electrons — e.g. NICS probe points
  BYSYM['bq'] = { z: 0, sym: 'Bq', mass: 0, rcov: 0.3, color: '#ff4fa3' };
  const GHOST = e => e === 'Bq' || e === 'X';
  const el = s => BYSYM[String(s).toLowerCase()] || ELEM[0];
  const VALENCE = { H: 1, B: 3, C: 4, N: 3, O: 2, F: 1, Si: 4, P: 3, S: 2, Cl: 1, Ge: 4, As: 3, Se: 2, Br: 1, Sn: 4, Sb: 3, Te: 2, I: 1, Al: 3, Ga: 3 };
  const XH = { C: 1.09, N: 1.01, O: 0.96, S: 1.34, P: 1.42, Si: 1.48, B: 1.19, H: 0.74, F: 0.92, Cl: 1.27, Br: 1.41, I: 1.61, Se: 1.46, Ge: 1.53 };
  const METALS = new Set('Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' '));

  function idealBond(e1, e2, o = 1) {
    if (e1 === 'H' && XH[e2]) return XH[e2];
    if (e2 === 'H' && XH[e1]) return XH[e1];
    let r = el(e1).rcov + el(e2).rcov;
    if ((METALS.has(e1) && 'NOS'.includes(e2)) || (METALS.has(e2) && 'NOS'.includes(e1))) r += 0.1; // dative M-L
    const f = o >= 3 ? 0.78 : o >= 2 ? 0.87 : o > 1 ? 0.91 : 1;
    return +(r * f).toFixed(4);
  }

  // ---------- vector math ----------
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const len = a => Math.hypot(a[0], a[1], a[2]);
  const norm = a => { const l = len(a); return l > 1e-12 ? mul(a, 1 / l) : [0, 0, 0]; };
  const DEG = 180 / Math.PI;
  function anyPerp(v) {
    const t = Math.abs(v[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
    return norm(cross(v, t));
  }
  function rotAxis(p, o, n, th) { // Rodrigues: rotate p about axis n (unit) through o
    const v = sub(p, o), c = Math.cos(th), s = Math.sin(th);
    const r = add(add(mul(v, c), mul(cross(n, v), s)), mul(n, dot(n, v) * (1 - c)));
    return add(r, o);
  }
  function rotMat(n, th) {
    const [x, y, z] = n, c = Math.cos(th), s = Math.sin(th), C = 1 - c;
    return [[c + x * x * C, x * y * C - z * s, x * z * C + y * s],
            [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
            [z * x * C - y * s, z * y * C + x * s, c + z * z * C]];
  }
  const mv = (M, v) => [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2], M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]];
  const mm = (A, B) => A.map((r, i) => [0, 1, 2].map(j => A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j]));
  const mT = A => [0, 1, 2].map(i => [A[0][i], A[1][i], A[2][i]]);
  function alignMat(u, w) { // rotation taking unit u to unit w
    const c = dot(u, w);
    if (c > 1 - 1e-10) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    if (c < -1 + 1e-10) return rotMat(anyPerp(u), Math.PI);
    return rotMat(norm(cross(u, w)), Math.acos(Math.max(-1, Math.min(1, c))));
  }

  // ---------- molecule ----------
  const clone = m => ({ atoms: m.atoms.map(a => a.fz ? { el: a.el, p: a.p.slice(), fz: 1 } : { el: a.el, p: a.p.slice() }), bonds: m.bonds.map(b => ({ a: b.a, b: b.b, o: b.o })) });
  const empty = () => ({ atoms: [], bonds: [] });
  function nbrs(m, i) { const r = []; for (const b of m.bonds) { if (b.a === i) r.push(b.b); else if (b.b === i) r.push(b.a); } return r; }
  function adj(m) { const A = m.atoms.map(() => []); for (const b of m.bonds) { A[b.a].push(b.b); A[b.b].push(b.a); } return A; }
  function findBond(m, i, j) { return m.bonds.findIndex(b => (b.a === i && b.b === j) || (b.a === j && b.b === i)); }
  function setBondOrder(m, i, j, o) {
    const k = findBond(m, i, j);
    if (o <= 0) { if (k >= 0) m.bonds.splice(k, 1); return; }
    if (k >= 0) m.bonds[k].o = o; else m.bonds.push({ a: Math.min(i, j), b: Math.max(i, j), o });
  }
  function perceiveBonds(m, scale = 1.2) {
    const keep = new Map();
    for (const b of m.bonds) keep.set(Math.min(b.a, b.b) + ',' + Math.max(b.a, b.b), b.o);
    m.bonds = [];
    const n = m.atoms.length;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      const ai = m.atoms[i], aj = m.atoms[j];
      if (GHOST(ai.el) || GHOST(aj.el)) continue;
      if (ai.el === 'H' && aj.el === 'H') { if (len(sub(ai.p, aj.p)) > 0.85) continue; }
      const d = len(sub(ai.p, aj.p));
      const lim = (el(ai.el).rcov + el(aj.el).rcov) * scale;
      if (d > 0.4 && d < lim) m.bonds.push({ a: i, b: j, o: keep.get(i + ',' + j) || 1 });
    }
    return m;
  }
  // ---------- bond orders from the structure (for .xyz/.log/.cif and "結合を再認識") ----------
  // Every atom gets a "free valence" (valence − σ bonds; bonds to metals do not count, hypervalent S/P by their
  // number of neighbours). Free valences are paired over bonds by a maximum matching (Edmonds' blossom algorithm,
  // atoms split into one vertex per free valence so that triple bonds are possible). Shorter bonds are tried first,
  // and carbons are satisfied before hetero atoms, and those before metal-bound atoms (so a porphyrin dianion leaves
  // two N, not two C, without a double bond). Benzenoid 6-rings and pyrrole/furan/thiophene-type 5-rings become 1.5.
  function maxMatching(n, G, order, match) {
    const base = new Array(n), p = new Array(n), used = new Array(n), blossom = new Array(n);
    const lca = (a, b) => {
      const seen = new Array(n).fill(false);
      for (;;) { a = base[a]; seen[a] = true; if (match[a] === -1) break; a = p[match[a]]; }
      for (;;) { b = base[b]; if (seen[b]) return b; b = p[match[b]]; }
    };
    const markPath = (v, b, child) => {
      while (base[v] !== b) { blossom[base[v]] = blossom[base[match[v]]] = true; p[v] = child; child = match[v]; v = p[match[v]]; }
    };
    const findPath = root => {
      used.fill(false); p.fill(-1); for (let i = 0; i < n; i++) base[i] = i;
      used[root] = true; const q = [root];
      for (let h = 0; h < q.length; h++) {
        const v = q[h];
        for (const to of G[v]) {
          if (base[v] === base[to] || match[v] === to) continue;
          if (to === root || (match[to] !== -1 && p[match[to]] !== -1)) {
            const cb = lca(v, to); blossom.fill(false);
            markPath(v, cb, to); markPath(to, cb, v);
            for (let i = 0; i < n; i++) if (blossom[base[i]]) { base[i] = cb; if (!used[i]) { used[i] = true; q.push(i); } }
          } else if (p[to] === -1) {
            p[to] = v;
            if (match[to] === -1) return to;
            used[match[to]] = true; q.push(match[to]);
          }
        }
      }
      return -1;
    };
    for (const v of order) {
      if (match[v] !== -1) continue;
      let u = findPath(v);
      while (u !== -1) { const pv = p[u], ppv = match[pv]; match[u] = pv; match[pv] = u; u = ppv; }
    }
    return match;
  }
  function assignBondOrders(m, opts = {}) {
    const n = m.atoms.length, A = adj(m), isM = i => METALS.has(m.atoms[i].el);
    for (const b of m.bonds) b.o = 1;
    const lig = i => A[i].filter(j => !isM(j) && !GHOST(m.atoms[j].el));
    const small = new Set(rings(m, 5).flat());   // in 3–5 rings an sp2 angle is small too
    const geo = opts.mode !== 'h';   // 'geom' (default): judge from heavy-atom angles and bond lengths, ignore the H
    const rel = b => len(sub(m.atoms[b.a].p, m.atoms[b.b].p)) / idealBond(m.atoms[b.a].el, m.atoms[b.b].el, 1);
    const ang = (x, y) => Math.acos(Math.max(-1, Math.min(1, dot(x, y)))) * DEG;
    const relTo = (i, j) => len(sub(m.atoms[i].p, m.atoms[j].p)) / idealBond(m.atoms[i].el, m.atoms[j].el, 1);
    const free = m.atoms.map((a, i) => {
      if (a.el === 'H' || isM(i) || GHOST(a.el) || VALENCE[a.el] === undefined) return 0;
      const L = lig(i), H = L.filter(j => m.atoms[j].el !== 'H');
      const k = geo ? H.length : L.length; let v = VALENCE[a.el];
      if ((a.el === 'S' || a.el === 'Se' || a.el === 'Te') && k >= 3) v = k === 3 ? 4 : 6;
      if ((a.el === 'P' || a.el === 'As') && k >= 4) v = 5;
      if (a.el === 'N' && k === 3 && L.some(j => m.atoms[j].el === 'O' && lig(j).length === 1)) v = 4; // nitro, N-oxide
      let f = Math.max(0, Math.min(2, v - k));
      if (!f) return 0;
      if (geo) {
        if ('PSAsSeTe'.includes(a.el) && a.el !== 'A') return f;   // hypervalent: by the number of neighbours only
        // hybridisation from the heavy neighbours: planar 3 → sp2, pyramidal → sp3; 2 neighbours: linear → sp,
        // ~120° → sp2, ~109° → sp3 (in 3–5 rings by bond length); 1 neighbour: by the length of its bond
        const dv = H.map(j => norm(sub(m.atoms[j].p, a.p)));
        let hyb;
        if (k >= 4) hyb = 3;
        else if (k === 3) hyb = ang(dv[0], dv[1]) + ang(dv[1], dv[2]) + ang(dv[0], dv[2]) > 340 ? 2 : 3;
        else if (k === 2) {
          if (small.has(i)) hyb = Math.min(relTo(i, H[0]), relTo(i, H[1])) < 0.95 ? 2 : 3;
          else { const q = ang(dv[0], dv[1]); hyb = q > 165 ? 1 : q > 113 ? 2 : 3; }
        } else if (k === 1) { const r = relTo(i, H[0]); hyb = r < 0.83 ? 1 : r < ('OS'.includes(a.el) ? 0.93 : 0.9) ? 2 : 3; }   // C=O, N=O up to 0.93
        else hyb = 3;
        return Math.min(f, 3 - hyb);
      }
      // H mode: the H count decides; only clearly sp3 shapes are excluded
      const dv = L.map(j => norm(sub(m.atoms[j].p, a.p)));
      if (k === 3 && 'CNB'.includes(a.el) && ang(dv[0], dv[1]) + ang(dv[1], dv[2]) + ang(dv[0], dv[2]) < 345) f = 0;
      if (f && k === 2 && a.el === 'C' && !small.has(i)) { const q = ang(dv[0], dv[1]); f = q < 113 ? 0 : q < 150 ? Math.min(f, 1) : f; }
      return f;
    });
    // anionic donors: a metal in its usual oxidation state takes electrons from N of 5-membered rings (porphyrin,
    // phthalocyanine dianions) or from terminal O/S (phenolate, carboxylate, acac) bound to it
    const OX = { Li: 1, Na: 1, K: 1, Rb: 1, Cs: 1, Ag: 1, Al: 3, Ga: 3, In: 3, Sc: 3, Y: 3, La: 3, Bi: 3, Lu: 3, Gd: 3, Eu: 3 };
    const ring5 = new Set(rings(m, 5).filter(r => r.length === 5).flat());
    const metals = m.atoms.map((a, i) => i).filter(isM);
    const donors = mi => A[mi].filter(j => free[j] > 0 && ((m.atoms[j].el === 'N' && ring5.has(j)) || ('OS'.includes(m.atoms[j].el) && lig(j).length === 1)));
    const solve = qs => {
      const vid = [], owner = [];
      m.atoms.forEach((a, i) => { vid[i] = []; for (let k = 0; k < free[i]; k++) { vid[i].push(owner.length); owner.push(i); } });
      const dum = [];
      metals.forEach((mi, k) => { for (let c = 0; c < qs[k]; c++) { dum.push({ v: owner.length, mi }); owner.push(-1); } });
      const N = owner.length, G = Array.from({ length: N }, () => []);
      for (const { b } of cand) for (const x of vid[b.a]) for (const y of vid[b.b]) { G[x].push(y); G[y].push(x); }
      for (const { v, mi } of dum) for (const j of donors(mi)) for (const y of vid[j]) { G[v].push(y); G[y].push(v); }
      const match = new Array(N).fill(-1);
      const take = b => { const x = vid[b.a].find(v => match[v] === -1), y = vid[b.b].find(v => match[v] === -1); if (x === undefined || y === undefined) return; match[x] = y; match[y] = x; };
      // start from the clearly multiple bonds (short ones) between atoms that are not bound to a metal
      for (const { b, r } of cand) if (r < 0.9 && !onM(b.a) && !onM(b.b)) take(b);
      for (const { b, r } of cand) if (r < 0.82 && !onM(b.a) && !onM(b.b)) take(b);   // triple
      // carbons first, then hetero atoms, metal-bound last; within a class the atom with the shortest bond first
      const minRel = i => Math.min(1, ...cand.filter(c => c.b.a === i || c.b.b === i).map(c => c.r));
      const pri = x => owner[x] < 0 ? -1 : (onM(owner[x]) ? 4 : 0) + (m.atoms[owner[x]].el === 'C' ? 0 : 2) + (lig(owner[x]).length === 1 ? 1 : 0) + (geo && lig(owner[x]).some(j => m.atoms[j].el === 'H') && m.atoms[owner[x]].el !== 'C' ? 1 : 0) + minRel(owner[x]) * 0.5;
      const order = [...owner.keys()].sort((x, y) => pri(x) - pri(y) || x - y);
      maxMatching(N, G, order, match);
      const bad = [...new Set(owner.filter((i, x) => i >= 0 && match[x] === -1 && !onM(i)))];
      const dumOk = dum.every(d => match[d.v] !== -1);
      return { vid, owner, match, bad, dumOk };
    };
    const onM = i => A[i].some(isM);
    const cand = m.bonds.filter(b => free[b.a] && free[b.b] && rel(b) < (geo ? 0.97 : 1.03)).map(b => ({ b, r: rel(b) })).sort((x, y) => x.r - y.r);
    // try the usual oxidation states first, then fewer anionic donors; keep the first that satisfies every non-metal-bound atom
    const q0 = metals.map(mi => Math.min(OX[m.atoms[mi].el] || 2, donors(mi).length));
    let best = null;
    for (let s = 0; s <= Math.max(0, ...q0); s++) {
      const r = solve(q0.map(q => Math.max(0, q - s)));
      if (!best || r.bad.length < best.bad.length) best = r;
      if (!r.bad.length && r.dumOk) { best = r; break; }
    }
    const { owner, match } = best;
    for (let x = 0; x < owner.length; x++) { const y = match[x]; if (y > x && owner[x] >= 0 && owner[y] >= 0) { const k = findBond(m, owner[x], owner[y]); if (k >= 0) m.bonds[k].o = Math.min(3, m.bonds[k].o + 1); } }
    // atoms whose valence is still short (charges, radicals, missing H), counting aromatic bonds as 1.5
    const val = m.atoms.map((a, i) => {
      if (a.el === 'H' || isM(i) || GHOST(a.el) || VALENCE[a.el] === undefined || onM(i)) return 0;
      const k = lig(i).length; let v = VALENCE[a.el];
      if ((a.el === 'S' || a.el === 'Se' || a.el === 'Te') && k >= 3) v = k === 3 ? 4 : 6;
      if ((a.el === 'P' || a.el === 'As') && k >= 4) v = 5;
      if (a.el === 'N' && k === 3 && lig(i).some(j => m.atoms[j].el === 'O' && lig(j).length === 1)) v = 4;
      return v;
    });
    if (opts.aromatic !== false) markAromatic(m);
    const sum = m.atoms.map(() => 0);
    for (const b of m.bonds) if (!isM(b.a) && !isM(b.b)) { sum[b.a] += b.o; sum[b.b] += b.o; }
    const unsatisfied = m.atoms.map((a, i) => i).filter(i => val[i] && sum[i] < val[i] - 0.4);
    return { unsatisfied };
  }
  function markAromatic(m) {
    const R = rings(m, 6).filter(r => r.length === 5 || r.length === 6);
    const bondIn = (r, k) => findBond(m, r[k], r[(k + 1) % r.length]);
    let changed = true;
    while (changed) {
      changed = false;
      for (const r of R) {
        const bs = r.map((x, k) => m.bonds[bondIn(r, k)]);
        if (bs.some(b => !b) || bs.every(b => b.o === 1.5)) continue;
        if (bs.some(b => b.o === 3)) continue;
        const pi = r.map(i => bs.some(b => (b.a === i || b.b === i) && (b.o === 2 || b.o === 1.5)));
        const ok6 = r.length === 6 && r.every(i => 'CN'.includes(m.atoms[i].el) || m.atoms[i].el === 'B') && pi.every(Boolean);
        const lone = r.filter((i, k) => !pi[k]);
        const ok5 = r.length === 5 && lone.length === 1 && ['N', 'O', 'S', 'Se', 'Te', 'P'].includes(m.atoms[lone[0]].el)
          && r.every(i => i === lone[0] || 'CN'.includes(m.atoms[i].el)) && bs.filter(b => b.o === 2).length + bs.filter(b => b.o === 1.5).length / 2 >= 1.5;
        if (ok6 || ok5) { bs.forEach(b => { b.o = 1.5; }); changed = true; }
      }
    }
  }
  function deleteAtoms(m, idxs) {
    const del = new Set(idxs), map = []; let k = 0;
    m.atoms.forEach((a, i) => { map[i] = del.has(i) ? -1 : k++; });
    m.atoms = m.atoms.filter((a, i) => !del.has(i));
    m.bonds = m.bonds.filter(b => map[b.a] >= 0 && map[b.b] >= 0).map(b => ({ a: map[b.a], b: map[b.b], o: b.o }));
    return map;
  }
  function formula(m) {
    const c = {}; m.atoms.forEach(a => { if (!GHOST(a.el)) c[a.el] = (c[a.el] || 0) + 1; });
    const keys = Object.keys(c);
    const ord = c.C ? ['C', 'H', ...keys.filter(k => k !== 'C' && k !== 'H').sort()] : keys.sort();
    return ord.filter(k => c[k]).map(k => k + (c[k] > 1 ? c[k] : '')).join('');
  }

  // ---------- measurements ----------
  const dist = (m, i, j) => len(sub(m.atoms[i].p, m.atoms[j].p));
  function angle3(a, b, c) { const u = norm(sub(a, b)), v = norm(sub(c, b)); return Math.acos(Math.max(-1, Math.min(1, dot(u, v)))) * DEG; }
  function dihed4(a, b, c, d) {
    const b1 = sub(b, a), b2 = sub(c, b), b3 = sub(d, c);
    const n1 = cross(b1, b2), n2 = cross(b2, b3);
    return Math.atan2(len(b2) * dot(b1, n2), dot(n1, n2)) * DEG;
  }
  const angle = (m, i, j, k) => angle3(m.atoms[i].p, m.atoms[j].p, m.atoms[k].p);
  const dihedral = (m, i, j, k, l) => dihed4(m.atoms[i].p, m.atoms[j].p, m.atoms[k].p, m.atoms[l].p);

  // ---------- moving groups ----------
  // atoms reachable from `start` without using the bond start–block
  function side(m, start, block) {
    const A = adj(m), seen = new Set([start]), st = [start]; let ring = false;
    while (st.length) {
      const x = st.pop();
      for (const y of A[x]) {
        if (x === start && y === block) continue;
        if (y === block) ring = true;
        if (!seen.has(y)) { seen.add(y); st.push(y); }
      }
    }
    if (ring) { // fall back: the atom plus its terminal neighbours
      const s = new Set([start]);
      for (const y of A[start]) if (y !== block && A[y].length === 1) s.add(y);
      return { set: [...s], ring: true };
    }
    return { set: [...seen], ring: false };
  }
  function moving(m, atom, other, mode) {
    if (mode === 'fixed') return { set: [], ring: false };
    if (mode === 'atom') return { set: [atom], ring: false };
    return side(m, atom, other);
  }
  // modes: 'fixed' | 'group' | 'atom'
  function setDistance(m, i, j, target, modeI = 'fixed', modeJ = 'group') {
    const gi = moving(m, i, j, modeI), gj = moving(m, j, i, modeJ);
    const u = norm(sub(m.atoms[j].p, m.atoms[i].p));
    const delta = target - dist(m, i, j);
    const both = gi.set.length && gj.set.length;
    const dj = both ? delta / 2 : delta, di = both ? delta / 2 : delta;
    const si = new Set(gi.set);
    if (gj.set.length) for (const k of gj.set) if (!si.has(k)) m.atoms[k].p = add(m.atoms[k].p, mul(u, dj));
    if (gi.set.length) for (const k of gi.set) m.atoms[k].p = add(m.atoms[k].p, mul(u, -di));
    return { ring: gi.ring || gj.ring };
  }
  function setAngle(m, i, j, k, target, modeI = 'fixed', modeK = 'group') {
    const P = m.atoms;
    const a = sub(P[i].p, P[j].p), b = sub(P[k].p, P[j].p);
    let n = cross(a, b);
    if (len(n) < 1e-6) n = anyPerp(a);
    n = norm(n);
    const delta = (target - angle(m, i, j, k)) / DEG;
    const gi = moving(m, i, j, modeI), gk = moving(m, k, j, modeK);
    const both = gi.set.length && gk.set.length;
    const o = P[j].p.slice();
    const si = new Set(gi.set);
    if (gk.set.length) for (const x of gk.set) if (x !== j && !si.has(x)) P[x].p = rotAxis(P[x].p, o, n, both ? delta / 2 : delta);
    if (gi.set.length) for (const x of gi.set) if (x !== j) P[x].p = rotAxis(P[x].p, o, n, both ? -delta / 2 : -delta);
    return { ring: gi.ring || gk.ring };
  }
  function setDihedral(m, i, j, k, l, target, modeI = 'fixed', modeL = 'group') {
    const P = m.atoms;
    let delta = target - dihedral(m, i, j, k, l);
    while (delta > 180) delta -= 360; while (delta <= -180) delta += 360;
    delta /= DEG;
    const n = norm(sub(P[k].p, P[j].p)), o = P[j].p.slice();
    const mv_ = (atomEnd, pivot, block, mode) => {
      if (mode === 'fixed') return { set: [], ring: false };
      if (mode === 'atom') return { set: [atomEnd], ring: false };
      const s = side(m, pivot, block);
      if (s.ring) { const r = side(m, atomEnd, pivot); return { set: r.ring ? [atomEnd] : r.set, ring: true }; }
      return s;
    };
    const gl = mv_(l, k, j, modeL), gi = mv_(i, j, k, modeI);
    const both = gi.set.length && gl.set.length;
    const si = new Set(gi.set);
    // positive rotation about j->k increases the dihedral i-j-k-l
    if (gl.set.length) for (const x of gl.set) if (x !== j && x !== k && !si.has(x)) P[x].p = rotAxis(P[x].p, o, n, both ? delta / 2 : delta);
    if (gi.set.length) for (const x of gi.set) if (x !== j && x !== k) P[x].p = rotAxis(P[x].p, o, n, both ? -delta / 2 : -delta);
    return { ring: gi.ring || gl.ring };
  }

  // ---------- ideal geometries ----------
  const T1 = -1 / 3, T2 = Math.sqrt(8) / 3;
  const TET = [[1, 0, 0], [T1, T2, 0], [T1, T2 * Math.cos(2 * Math.PI / 3), T2 * Math.sin(2 * Math.PI / 3)], [T1, T2 * Math.cos(4 * Math.PI / 3), T2 * Math.sin(4 * Math.PI / 3)]];
  const TRI = [[1, 0, 0], [-0.5, Math.sqrt(3) / 2, 0], [-0.5, -Math.sqrt(3) / 2, 0]];
  const LIN = [[1, 0, 0], [-1, 0, 0]];
  const SQP = [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]];
  const TBP = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -0.5, Math.sqrt(3) / 2], [0, -0.5, -Math.sqrt(3) / 2]];
  const OCT = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
  const GEOMS = {
    atom: { label: '原子のみ', dirs: [], nH: 0 },
    g1: { label: '1配位', dirs: [[1, 0, 0]], nH: 1 },
    lin: { label: '直線', dirs: LIN, nH: 2 },
    bent2: { label: '折れ線 (sp2)', dirs: TRI, nH: 2 },
    bent3: { label: '折れ線 (sp3)', dirs: TET, nH: 2 },
    trig: { label: '三方平面', dirs: TRI, nH: 3 },
    pyr: { label: '三角錐', dirs: TET, nH: 3 },
    tet: { label: '四面体', dirs: TET, nH: 4 },
    sqp: { label: '平面四配位', dirs: SQP, nH: 4 },
    tbp: { label: '三方両錐', dirs: TBP, nH: 5 },
    oct: { label: '八面体', dirs: OCT, nH: 6 },
  };
  const DEFAULT_GEOM = { H: 'atom', C: 'tet', N: 'pyr', O: 'bent3', S: 'bent3', Se: 'bent3', P: 'pyr', As: 'pyr', B: 'trig', Al: 'trig', Si: 'tet', Ge: 'tet', F: 'g1', Cl: 'g1', Br: 'g1', I: 'g1' };
  function elementFragment(sym, gkey) {
    const g = GEOMS[gkey] || GEOMS.atom;
    const atoms = [{ el: sym, p: [0, 0, 0] }], bonds = [];
    const r = idealBond(sym, 'H', 1);
    for (let i = 0; i < g.nH; i++) { atoms.push({ el: 'H', p: mul(g.dirs[i], r) }); bonds.push({ a: 0, b: i + 1, o: 1 }); }
    return { atoms, bonds, anchor: 0, leave: g.nH ? 1 : -1 };
  }
  const FRAGS = D.fragments.map(f => ({
    key: f.key, label: f.label, group: f.group, anchor: f.anchor, leave: f.leave,
    atoms: f.atoms.map(a => ({ el: a[0], p: [a[1], a[2], a[3]] })),
    bonds: f.bonds.map(b => ({ a: b[0], b: b[1], o: b[2] })),
  }));
  const fragByKey = k => FRAGS.find(f => f.key === k);

  function appendFrag(m, F, coords, skip = -1) {
    const map = [], base = m.atoms.length; let k = 0;
    F.atoms.forEach((a, i) => { if (i === skip) { map[i] = -1; return; } map[i] = base + k++; m.atoms.push({ el: a.el, p: coords[i] }); });
    for (const b of F.bonds) if (map[b.a] >= 0 && map[b.b] >= 0) m.bonds.push({ a: map[b.a], b: map[b.b], o: b.o });
    return map;
  }
  // place a whole fragment at point Q; R (3x3) orients it (e.g. facing the viewer)
  function placeFragment(m, F, Q, R) {
    const isEl = F.atoms.length <= 7 && F.anchor === 0;
    const c = isEl ? F.atoms[0].p : F.atoms.reduce((s, a) => add(s, a.p), [0, 0, 0]).map(x => x / F.atoms.length);
    const coords = F.atoms.map(a => { const v = sub(a.p, c); return add(R ? mv(R, v) : v, Q); });
    const map = appendFrag(m, F, coords);
    return map;
  }
  // replace hydrogen t (bonded to one atom) with fragment F via its anchor
  function attachFragment(m, t, F) {
    const nb = nbrs(m, t);
    if (F.leave < 0) { // bare atom: just change element
      m.atoms[t].el = F.atoms[0].el;
      if (nb.length === 1) {
        const P = m.atoms[nb[0]].p, u = norm(sub(m.atoms[t].p, P));
        m.atoms[t].p = add(P, mul(u, idealBond(m.atoms[nb[0]].el, F.atoms[0].el, 1)));
      }
      return { newAtoms: [t] };
    }
    if (nb.length !== 1) { // free H: drop fragment there
      const Q = m.atoms[t].p.slice();
      deleteAtoms(m, [t]);
      const map = placeFragment(m, F, Q);
      return { newAtoms: map.filter(x => x >= 0) };
    }
    const p = nb[0], P = m.atoms[p].p, T = m.atoms[t].p;
    const A = F.atoms[F.anchor].p, L = F.atoms[F.leave].p;
    const uf = norm(sub(L, A)), dirPT = norm(sub(T, P)), w = mul(dirPT, -1);
    const R = alignMat(uf, w);
    const pos = add(P, mul(dirPT, idealBond(m.atoms[p].el, F.atoms[F.anchor].el, 1)));
    const base = F.atoms.map(a => add(mv(R, sub(a.p, A)), pos));
    // choose spin around the new bond that keeps the fragment away from the rest
    const others = m.atoms.filter((a, i) => i !== t).map(a => a.p);
    let best = base, bestScore = -Infinity;
    for (let s = 0; s < 36; s++) {
      const th = s * Math.PI / 18;
      const c = base.map(q => rotAxis(q, pos, w, th));
      let sc = 0;
      c.forEach((q, i) => {
        if (i === F.leave || i === F.anchor) return;
        for (const o of others) { const d = len(sub(q, o)); if (d < 3.5) sc -= 1 / (d * d * d * d * d * d + 1e-3); }
      });
      if (sc > bestScore + 1e-9) { bestScore = sc; best = c; }
    }
    // remove t, then append (indices shift for atoms after t)
    deleteAtoms(m, [t]);
    const pp = p > t ? p - 1 : p;
    const map = appendFrag(m, F, best, F.leave);
    m.bonds.push({ a: pp, b: map[F.anchor], o: 1 });
    return { newAtoms: map.filter(x => x >= 0) };
  }

  // ---------- ring fusion: share an edge ----------
  // an edge usable for fusion: two bonded non-H atoms that each carry at least one H
  const hOf = (m, i) => nbrs(m, i).filter(k => m.atoms[k].el === 'H');
  function fusableEdge(m, i, j) {
    if (i === j || findBond(m, i, j) < 0) return false;
    const ok = k => m.atoms[k].el !== 'H' && !GHOST(m.atoms[k].el) && hOf(m, k).length > 0;
    return ok(i) && ok(j);
  }
  function fusableEdges(F) { return F.bonds.filter(b => fusableEdge(F, b.a, b.b)).map(b => [b.a, b.b]); }
  // local frame of edge i–j: e along the edge, w perpendicular to it pointing away from the rest of the molecule
  function edgeFrame(m, i, j) {
    const Pi = m.atoms[i].p, Pj = m.atoms[j].p, M = mul(add(Pi, Pj), 0.5), e = norm(sub(Pj, Pi));
    const heavy = [...nbrs(m, i).filter(k => k !== j), ...nbrs(m, j).filter(k => k !== i)].filter(k => m.atoms[k].el !== 'H');
    let w;
    const perp = v => sub(v, mul(e, dot(v, e)));
    if (heavy.length) w = mul(perp(sub(heavy.reduce((s, k) => add(s, m.atoms[k].p), [0, 0, 0]).map(x => x / heavy.length), M)), -1);
    if (!w || len(w) < 1e-3) { const hs = [...hOf(m, i), ...hOf(m, j)]; w = perp(sub(hs.reduce((s, k) => add(s, m.atoms[k].p), [0, 0, 0]).map(x => x / hs.length), M)); }
    if (len(w) < 1e-3) w = anyPerp(e);
    w = norm(w);
    return { M, e, w, n: cross(e, w) };
  }
  // Ring fusion: F's edge fa–fb is laid onto m's edge i–j, in the plane of m's ring, on the side away from it.
  // The shared atoms keep m's elements; F's copies of them and their H are dropped, and each shared atom
  // keeps min(H in m, H in F) − 1 hydrogens (benzene+benzene → 0, cyclohexane+cyclohexane → 1, as in decalin).
  // orient = 0..3: bit 0 swaps the ends of F's edge (fa→j), bit 1 mirrors F through the ring plane (puckering of a
  // saturated ring). The H kept on a shared sp3 atom is the one pointing away from the new ring, so two chairs give trans-decalin
  function fuseCoords(m, i, j, F, fa, fb, orient) {
    const T = edgeFrame(m, i, j), S_ = edgeFrame(F, fa, fb);
    // F's w points away from F's own ring; it must point back into m, i.e. along −T.w
    const e = orient & 1 ? mul(T.e, -1) : T.e, w = mul(T.w, -1), n = mul(cross(e, w), orient & 2 ? -1 : 1);
    // orthogonal map taking (S.e, S.w, S.n) to (e, w, n): a rotation, or a rotation + reflection when mirrored
    const R = [0, 1, 2].map(r => [0, 1, 2].map(c => e[r] * S_.e[c] + w[r] * S_.w[c] + n[r] * S_.n[c]));
    return F.atoms.map(a => add(mv(R, sub(a.p, S_.M)), T.M));
  }
  // fuse ring fragment F onto edge i–j of m; F's edge fa–fb becomes i–j. orient: see fuseCoords; null = try all four and
  // keep the one with the lowest force-field energy after relaxing the junction (the others are listed in `order`)
  function fuseFragment(m, i, j, F, fa, fb, orient = null, opts = {}) {
    if (!fusableEdge(m, i, j)) throw new Error('fuse: the molecule edge needs H on both atoms');
    if (!fusableEdge(F, fa, fb)) throw new Error('fuse: the fragment edge needs H on both atoms');
    if (orient === null) {
      const tries = [0, 1, 2, 3].map(o => { const c = clone(m); const r = fuseOnce(c, i, j, F, fa, fb, o, opts); return { o, c, r, E: r.E }; });
      // sort by energy and drop orientations that give the same structure (e.g. both ends of a symmetric edge)
      tries.sort((a, b) => a.E - b.E);
      const same = (A, B) => A.atoms.every(a => B.atoms.some(b => b.el === a.el && len(sub(a.p, b.p)) < 0.15));
      const uniq = [];
      for (const t of tries) if (!uniq.some(u => same(u.c, t.c))) uniq.push(t);
      const best = uniq[0];
      m.atoms = best.c.atoms; m.bonds = best.c.bonds;
      return { ...best.r, orient: best.o, order: uniq.map(u => u.o) };
    }
    const r = fuseOnce(m, i, j, F, fa, fb, orient, opts);
    return { ...r, orient, order: [orient] };
  }
  function fuseOnce(m, i, j, F, fa, fb, orient, opts) {
    const flip = !!(orient & 1);
    const drop = new Set([fa, fb, ...hOf(F, fa), ...hOf(F, fb)]);
    const X = fuseCoords(m, i, j, F, fa, fb, orient);
    const share = flip ? { [fa]: j, [fb]: i } : { [fa]: i, [fb]: j };
    // H to remove from the shared atoms of m: those pointing most into the new ring
    const { w } = edgeFrame(m, i, j), rm = [];
    for (const [s, f] of [[i, flip ? fb : fa], [j, flip ? fa : fb]]) {
      const hs = hOf(m, s), keep = Math.max(0, Math.min(hs.length, hOf(F, f).length) - 1);
      hs.sort((x, y) => dot(sub(m.atoms[y].p, m.atoms[s].p), w) - dot(sub(m.atoms[x].p, m.atoms[s].p), w));
      rm.push(...hs.slice(0, hs.length - keep));
    }
    // a hetero atom of F at the shared position replaces a carbon of m (benzene + pyrrole N1–C2 → indolizine)
    for (const [s, f] of [[i, flip ? fb : fa], [j, flip ? fa : fb]]) if (m.atoms[s].el === 'C' && F.atoms[f].el !== 'C') m.atoms[s].el = F.atoms[f].el;
    // shared edge: the higher bond order (an aromatic side keeps it aromatic, e.g. tetralin)
    const bm = m.bonds[findBond(m, i, j)], bf = F.bonds[findBond(F, fa, fb)];
    bm.o = Math.max(bm.o, bf.o);
    const map = [], base = m.atoms.length; let k = 0;
    F.atoms.forEach((a, q) => { if (drop.has(q)) { map[q] = share[q] ?? -1; return; } map[q] = base + k++; m.atoms.push({ el: a.el, p: X[q] }); });
    for (const b of F.bonds) {
      if ((b.a === fa && b.b === fb) || (b.a === fb && b.b === fa)) continue;
      const a = map[b.a], c = map[b.b];
      if (a >= 0 && c >= 0) m.bonds.push({ a, b: c, o: b.o });
    }
    let added = map.filter(x => x >= base);
    const idx = deleteAtoms(m, rm);
    added = added.map(x => idx[x]);
    const ii = idx[i], jj = idx[j];
    let E = 0;
    if (opts.clean !== false) { // relax only the new ring, the shared atoms and their H
      const mov = [...new Set([...added, ii, jj, ...hOf(m, ii), ...hOf(m, jj)])];
      E = clean(m, mov).E;
    }
    let minD = Infinity;
    const near = new Set([...added, ii, jj]);
    for (const a of added) m.atoms.forEach((b, q) => { if (!near.has(q) && !nbrs(m, a).includes(q)) minD = Math.min(minD, len(sub(m.atoms[a].p, b.p))); });
    return { newAtoms: added, shared: [ii, jj], removedH: rm.length + drop.size - 2, minDist: minD, E };
  }

  // ---------- copy / paste ----------
  // copy the selected atoms; bonds cut by the selection are capped with H (these become attach sites)
  function extractFragment(m, idxs, cap = true) {
    const set = new Set(idxs), map = new Map();
    const atoms = [], bonds = [], caps = [];
    [...set].sort((a, b) => a - b).forEach(i => { map.set(i, atoms.length); atoms.push({ el: m.atoms[i].el, p: m.atoms[i].p.slice() }); });
    for (const b of m.bonds) {
      const ia = set.has(b.a), ib = set.has(b.b);
      if (ia && ib) bonds.push({ a: map.get(b.a), b: map.get(b.b), o: b.o });
      else if (cap && (ia || ib) && b.o >= 1 && b.o < 2) {
        const inn = ia ? b.a : b.b, out = ia ? b.b : b.a;
        if (m.atoms[inn].el === 'H') continue;
        const u = norm(sub(m.atoms[out].p, m.atoms[inn].p));
        atoms.push({ el: 'H', p: add(m.atoms[inn].p, mul(u, idealBond(m.atoms[inn].el, 'H', 1))) });
        bonds.push({ a: map.get(inn), b: atoms.length - 1, o: 1 });
        caps.push(atoms.length - 1);
      }
    }
    return { atoms, bonds, caps };
  }
  // insert a fragment (coordinates as given, shifted by `shift`); returns the new atom indices
  function insertFragment(m, F, shift = [0, 0, 0]) {
    const map = appendFrag(m, F, F.atoms.map(a => add(a.p, shift)));
    return map.filter(x => x >= 0);
  }
  // atoms on `start`'s side of the bond start–block; null if the bond is in a ring
  function branch(m, start, block) {
    const A = adj(m), seen = new Set([start]), st = [start];
    while (st.length) {
      const x = st.pop();
      for (const y of A[x]) {
        if (x === start && y === block) continue;
        if (y === block) return null;
        if (!seen.has(y)) { seen.add(y); st.push(y); }
      }
    }
    return [...seen];
  }
  // remove the selected atoms and put H where bonds to the rest were cut
  function cutAndCap(m, idxs) {
    const set = new Set(idxs);
    for (const b of m.bonds.slice()) {
      const ia = set.has(b.a), ib = set.has(b.b);
      if (ia === ib || b.o < 1 || b.o >= 2) continue;
      const keep = ia ? b.b : b.a, gone = ia ? b.a : b.b;
      if (m.atoms[keep].el === 'H' || METALS.has(m.atoms[keep].el)) continue;
      const u = norm(sub(m.atoms[gone].p, m.atoms[keep].p));
      m.atoms.push({ el: 'H', p: add(m.atoms[keep].p, mul(u, idealBond(m.atoms[keep].el, 'H', 1))) });
      m.bonds.push({ a: keep, b: m.atoms.length - 1, o: 1 });
    }
    return deleteAtoms(m, idxs);
  }
  function component(m, i) {
    const A = adj(m), seen = new Set([i]), st = [i];
    while (st.length) { const x = st.pop(); for (const y of A[x]) if (!seen.has(y)) { seen.add(y); st.push(y); } }
    return [...seen];
  }

  // ---------- points from a set of atoms (NICS) ----------
  function centroid(m, idxs) { return idxs.reduce((s_, i) => add(s_, m.atoms[i].p), [0, 0, 0]).map(x => x / idxs.length); }
  function ringNormal(m, idxs) { // best-fit plane normal (smallest principal axis)
    const c = centroid(m, idxs), S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    idxs.forEach(i => { const d = sub(m.atoms[i].p, c); for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += d[a] * d[b]; });
    return jacobi(S).vecs[0];
  }
  function addAtomAt(m, elSym, p) { m.atoms.push({ el: elSym, p: p.slice() }); return m.atoms.length - 1; }

  // ---------- rings and NICS point sets ----------
  // smallest ring through each bond (metals and ghosts left out), up to maxSize atoms; each ring in path order
  function rings(m, maxSize = 8) {
    const A = adj(m), skip = i => GHOST(m.atoms[i].el) || METALS.has(m.atoms[i].el);
    const seen = new Set(), out = [];
    for (const b of m.bonds) {
      if (skip(b.a) || skip(b.b) || b.o <= 0) continue;
      const prev = new Map([[b.a, -1]]), depth = new Map([[b.a, 0]]), q = [b.a]; let found = false;
      for (let h = 0; h < q.length && !found; h++) {
        const x = q[h]; if (depth.get(x) >= maxSize - 1) break;
        for (const y of A[x]) {
          if (skip(y) || prev.has(y) || (x === b.a && y === b.b)) continue;
          prev.set(y, x); depth.set(y, depth.get(x) + 1);
          if (y === b.b) { found = true; break; }
          q.push(y);
        }
      }
      if (!found) continue;
      const path = []; for (let x = b.b; x !== -1; x = prev.get(x)) path.push(x);
      if (path.length > maxSize) continue;
      const key = [...path].sort((p_, q_) => p_ - q_).join(',');
      if (seen.has(key)) continue; seen.add(key); out.push(path);
    }
    return out.sort((p_, q_) => p_.length - q_.length || Math.min(...p_) - Math.min(...q_));
  }
  // plane frame of a set of atoms: centroid c, unit normal n and in-plane axes u, v (u x v = n).
  // A plane already lying on a Cartesian plane (within ~2 deg) uses the Cartesian axes, so grids get round coordinates.
  function nicsFrame(m, idxs) {
    const c = centroid(m, idxs), ax = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let n = ringNormal(m, idxs), u, v;
    const k = [2, 0, 1].find(k_ => Math.abs(n[k_]) > 0.9995);
    if (k !== undefined) { n = ax[k]; u = ax[(k + 1) % 3]; v = ax[(k + 2) % 3]; }
    else {
      if (n[0] + n[1] + n[2] < 0) n = mul(n, -1);
      u = sub(m.atoms[idxs[0]].p, c); u = sub(u, mul(n, dot(u, n)));
      u = len(u) > 1e-3 ? norm(u) : anyPerp(n); v = cross(n, u);
    }
    return { c, n, u, v };
  }
  const steps = (a, b, h) => { const out = []; if (!(h > 0)) return out; const k = Math.floor((b - a) / h + 1e-6); for (let i = 0; i <= k && i < 100000; i++) out.push(+(a + i * h).toFixed(6)); return out; };
  // NICS-Z scan: points on the normal through the centroid, t = from..to (both: also the negative side)
  function nicsScanPoints(m, idxs, { from = 0, to = 5, step = 0.1, both = false } = {}) {
    const f = nicsFrame(m, idxs);
    let ts = steps(from, to, step);
    if (both) ts = [...new Set([...ts.map(t => -t), ...ts])].sort((a, b) => a - b);
    return ts.map(t => add(f.c, mul(f.n, t)).map(v => Math.abs(v) < 1e-10 ? 0 : v));
  }
  // NICS-XY scan: points on the straight line p1 -> p2 (extended by ext at both ends), lifted by h along the normal of planeIdxs
  function nicsLinePoints(m, p1, p2, planeIdxs, { h = 1.7, step = 0.1, ext = 0 } = {}) {
    const d = sub(p2, p1), L = len(d); if (L < 1e-6) return [];
    const e = mul(d, 1 / L);
    let n = planeIdxs && planeIdxs.length >= 3 ? nicsFrame(m, planeIdxs).n : anyPerp(e);
    n = sub(n, mul(e, dot(n, e))); n = len(n) > 1e-6 ? norm(n) : anyPerp(e);
    return steps(-ext, L + ext, step).map(t => add(add(p1, mul(e, t)), mul(n, h)).map(v => Math.abs(v) < 1e-10 ? 0 : v));
  }
  // 2D NICS grid. plane 'par': parallel to the plane at height h; 'pu' / 'pv': perpendicular plane containing u (or v)
  // and the normal, shifted by h. The in-plane range covers every real atom plus margin; the normal range is +-half.
  // The centroid is always a grid node; points are listed with the first axis changing fastest.
  function nicsGridPoints(m, idxs, { plane = 'par', h = 1, step = 0.5, margin = 2, half = 4 } = {}) {
    const f = nicsFrame(m, idxs), real = m.atoms.filter(a => !GHOST(a.el));
    const span = ax => { const pr = real.map(a => dot(sub(a.p, f.c), ax)); return [Math.min(...pr) - margin, Math.max(...pr) + margin]; };
    const grid = r => { const a = Math.floor(r[0] / step + 1e-6) * step, b = Math.ceil(r[1] / step - 1e-6) * step; return steps(a, b, step); };
    let A1, A2, a1, a2, off;
    if (plane === 'par') { A1 = f.u; A2 = f.v; off = f.n; a1 = grid(span(f.u)); a2 = grid(span(f.v)); }
    else { A1 = plane === 'pu' ? f.u : f.v; A2 = f.n; off = plane === 'pu' ? f.v : f.u; a1 = grid(span(A1)); a2 = grid([-half, half]); }
    const pts = [];
    if (a1.length * a2.length > 200000) return { pts, n1: a1.length, n2: a2.length, frame: f };
    const z0 = v => v.map(t => Math.abs(t) < 1e-10 ? 0 : t);
    for (const y of a2) for (const x of a1) pts.push(z0(add(add(add(f.c, mul(A1, x)), mul(A2, y)), mul(off, h))));
    return { pts, n1: a1.length, n2: a2.length, frame: f };
  }

  // ---------- hydrogens ----------
  function hybridDomains(m, i, nbList) {
    let dbl = 0, tri = 0, aro = 0;
    for (const b of m.bonds) if (b.a === i || b.b === i) { if (b.o >= 3) tri++; else if (b.o >= 2) dbl++; else if (b.o > 1) aro++; }
    if (tri || dbl >= 2) return 2;
    if (dbl || aro) return 3;
    return 4;
  }
  function missingDirs(center, vs, domains, count, ref) {
    const n = vs.length;
    if (count <= 0) return [];
    if (n === 0) {
      const set = domains === 2 ? LIN : domains === 3 ? TRI : domains === 5 ? TBP : domains >= 6 ? OCT : TET;
      return set.slice(0, count);
    }
    const v1 = vs[0];
    let perp = ref ? sub(ref, mul(v1, dot(ref, v1))) : null;
    perp = perp && len(perp) > 1e-3 ? norm(perp) : anyPerp(v1);
    let out = [];
    if (domains === 2) out = n === 1 ? [mul(v1, -1)] : [];
    else if (domains === 3) {
      if (n === 1) { const c = Math.cos(2 * Math.PI / 3), s = Math.sin(2 * Math.PI / 3); out = [add(mul(v1, c), mul(perp, -s)), add(mul(v1, c), mul(perp, s))]; }
      else if (n === 2) out = [norm(mul(add(vs[0], vs[1]), -1))];
    } else if (domains === 4) {
      if (n === 1) {
        const c = -1 / 3, s = Math.sqrt(8) / 3, q = cross(v1, perp);
        out = [0, 1, 2].map(k => { const ph = Math.PI + k * 2 * Math.PI / 3; return add(mul(v1, c), mul(add(mul(perp, Math.cos(ph)), mul(q, Math.sin(ph))), s)); });
      } else if (n === 2) {
        const b = norm(mul(add(vs[0], vs[1]), -1)); let nn = cross(vs[0], vs[1]);
        nn = len(nn) < 1e-6 ? anyPerp(vs[0]) : norm(nn);
        const h = 54.735 / DEG; out = [add(mul(b, Math.cos(h)), mul(nn, Math.sin(h))), add(mul(b, Math.cos(h)), mul(nn, -Math.sin(h)))];
      } else if (n === 3) out = [norm(mul(add(add(vs[0], vs[1]), vs[2]), -1))];
    }
    if (!out.length) { // generic: align an ideal polyhedron and fill empty vertices
      const ideal = domains === 5 ? TBP : domains >= 6 ? OCT : domains === 3 ? TRI : domains === 2 ? LIN : TET;
      let R = alignMat(ideal[0], v1);
      if (n > 1) {
        const v2 = sub(vs[1], mul(v1, dot(vs[1], v1)));
        let bestA = 0, bestD = -2;
        for (let s = 0; s < 72; s++) {
          const Rs = mm(rotMat(v1, s * Math.PI / 36), R);
          const d = Math.max(...ideal.slice(1).map(x => dot(norm(mv(Rs, x)), vs[1])));
          if (d > bestD) { bestD = d; bestA = s; }
        }
        R = mm(rotMat(v1, bestA * Math.PI / 36), R);
      }
      const cand = ideal.map(x => mv(R, x)).filter(x => vs.every(v => dot(v, x) < 0.7));
      out = cand;
    }
    return out.slice(0, count);
  }
  function addHydrogens(m, only) {
    const n0 = m.atoms.length, added = [];
    const A = adj(m);
    for (let i = 0; i < n0; i++) {
      if (only && !only.includes(i)) continue;
      const a = m.atoms[i];
      if (a.el === 'H' || METALS.has(a.el) || VALENCE[a.el] === undefined) continue;
      let sum = 0;
      for (const b of m.bonds) if (b.a === i || b.b === i) sum += b.o;
      let val = VALENCE[a.el];
      if ((a.el === 'P' || a.el === 'S' || a.el === 'Se' || a.el === 'As') && sum > val) val = sum > val + 2 ? val + 4 : val + 2;
      const missing = Math.max(0, Math.round(val - sum - 1e-6));
      if (!missing) continue;
      const nb = A[i];
      const vs = nb.map(j => norm(sub(m.atoms[j].p, a.p)));
      let dom = hybridDomains(m, i);
      if (nb.length + missing > dom) dom = nb.length + missing;
      let ref = null;
      if (nb.length) { const j = nb[0]; const far = A[j].find(x => x !== i); if (far !== undefined) ref = norm(sub(m.atoms[far].p, m.atoms[j].p)); }
      const dirs = missingDirs(a.p, vs, dom, missing, ref);
      const r = idealBond(a.el, 'H', 1);
      for (const d of dirs) { m.atoms.push({ el: 'H', p: add(a.p, mul(d, r)) }); m.bonds.push({ a: i, b: m.atoms.length - 1, o: 1 }); added.push(m.atoms.length - 1); }
    }
    return added;
  }
  // re-place the hydrogens of the given atoms to match their current bond orders
  function rehydrogenate(m, idxs) {
    const hs = [];
    idxs.forEach(i => nbrs(m, i).forEach(j => { if (m.atoms[j].el === 'H' && nbrs(m, j).length === 1) hs.push(j); }));
    const map = deleteAtoms(m, hs);
    const targets = idxs.map(i => map[i]).filter(i => i >= 0);
    addHydrogens(m, targets);
    return map;
  }
  // put H on the atoms idxs by force: their H are removed and re-placed for the hybridisation hyb ('sp3' | 'sp2' | 'sp',
  // or null = from the bond orders) and the count n (null = what the hybridisation and the valence allow)
  function setHydrogens(m, idxs, hyb = null, n = null) {
    const D = { sp3: 4, sp2: 3, sp: 2 };
    const targets = [...new Set(idxs)].filter(i => m.atoms[i] && m.atoms[i].el !== 'H' && !GHOST(m.atoms[i].el));
    const hs = []; for (const i of targets) for (const j of nbrs(m, i)) if (m.atoms[j].el === 'H' && nbrs(m, j).length === 1) hs.push(j);
    const map = deleteAtoms(m, hs), added = [];
    for (const i0 of targets) {
      const i = map[i0]; if (i < 0) continue;
      const a = m.atoms[i], heavy = nbrs(m, i);
      let osum = 0; for (const b of m.bonds) if (b.a === i || b.b === i) osum += b.o;
      let dom = hyb ? D[hyb] : hybridDomains(m, i);
      let cnt = n;
      if (cnt === null) {
        cnt = Math.max(0, dom - heavy.length);
        if (VALENCE[a.el] !== undefined && !METALS.has(a.el)) cnt = Math.min(cnt, Math.max(0, Math.round(VALENCE[a.el] - osum - 1e-6)));
      }
      if (!cnt) continue;
      dom = Math.max(dom, heavy.length + cnt);
      const vs = heavy.map(j => norm(sub(m.atoms[j].p, a.p)));
      let ref = null;
      if (heavy.length) { const j = heavy[0]; const far = nbrs(m, j).find(x => x !== i); if (far !== undefined) ref = norm(sub(m.atoms[far].p, m.atoms[j].p)); }
      const r = idealBond(a.el, 'H', 1), dirs = missingDirs(a.p, vs, dom, cnt, ref);
      for (const d of dirs) { m.atoms.push({ el: 'H', p: add(a.p, mul(d, r)) }); m.bonds.push({ a: i, b: m.atoms.length - 1, o: 1 }); added.push(m.atoms.length - 1); }
    }
    return { map, added };
  }
  // change the element of atom i and reset its H to the chosen geometry (elementFragment's gkey):
  // H count = coordination of the geometry − heavy neighbours, capped by the valence left after the heavy bonds
  // (CH3–R → Cl gives Cl–R, C → N "pyr" gives NH2, a ring CH → N gives pyridine N). Returns the index map.
  function setElement(m, i, el, gkey) {
    const g = GEOMS[gkey] || GEOMS.atom;
    const hs = nbrs(m, i).filter(j => m.atoms[j].el === 'H' && nbrs(m, j).length === 1);
    const map = deleteAtoms(m, hs), k = map[i];
    m.atoms[k].el = el;
    const heavy = nbrs(m, k);
    if (heavy.length === 1) { // terminal atom: give it the right bond length (C–Cl 1.76 Å, not C–C)
      const j = heavy[0], b = m.bonds[findBond(m, j, k)], u = norm(sub(m.atoms[k].p, m.atoms[j].p));
      m.atoms[k].p = add(m.atoms[j].p, mul(u, idealBond(m.atoms[j].el, el, b.o)));
    }
    let n = Math.max(0, g.nH - heavy.length);
    if (VALENCE[el] !== undefined && !METALS.has(el)) {
      let sum = 0; for (const b of m.bonds) if (b.a === k || b.b === k) sum += b.o;
      let val = VALENCE[el];
      if ((el === 'P' || el === 'S' || el === 'Se' || el === 'As') && sum > val) val = sum > val + 2 ? val + 4 : val + 2;
      n = Math.min(n, Math.max(0, Math.round(val - sum - 1e-6)));
    }
    if (n) {
      const a = m.atoms[k], vs = heavy.map(j => norm(sub(m.atoms[j].p, a.p)));
      const dom = Math.max(g.dirs.length, heavy.length + n);
      let ref = null;
      if (heavy.length) { const j = heavy[0]; const far = nbrs(m, j).find(x => x !== k); if (far !== undefined) ref = norm(sub(m.atoms[far].p, m.atoms[j].p)); }
      const r = idealBond(el, 'H', 1);
      for (const d of missingDirs(a.p, vs, dom, n, ref)) { m.atoms.push({ el: 'H', p: add(a.p, mul(d, r)) }); m.bonds.push({ a: k, b: m.atoms.length - 1, o: 1 }); }
    }
    return map;
  }
  function removeHydrogens(m) { return deleteAtoms(m, m.atoms.map((a, i) => a.el === 'H' ? i : -1).filter(i => i >= 0)); }

  // ---------- Clean: corrective force field ----------
  // Design goals: fix what is clearly wrong (bad bonds/angles, pyramidalised sp2 centres, clashes)
  // and leave reasonable geometry alone. Flat-bottomed bond/angle terms, conjugation-aware bond
  // lengths, metal coordination kept as drawn, no torsion terms on macrocycles or rotatable
  // conjugated single bonds (so ruffled/saddled porphyrins and twisted meso-aryls are kept).
  const HALO = new Set(['F', 'Cl', 'Br', 'I', 'At']);
  const RING5 = { S: 92.2, Se: 88.0, Te: 82.5, O: 106.5 };
  // deviation (deg) of a dihedral from the nearest preferred value: 0/180 (kind 2) or 60/180/300 (kind 3)
  function torDev(phi, kind) {
    const p = ((phi % 360) + 360) % 360;
    if (kind === 2) { const d = p % 180; return Math.min(d, 180 - d); }
    const d = (p - 60 + 360) % 120; return Math.min(d, 120 - d);
  }
  function oopH(px, pj, py, pz) { const nn = cross(sub(py, pj), sub(pz, pj)), l = len(nn); return l < 1e-9 ? 0 : dot(sub(px, pj), nn) / l; }
  function buildFF(m, movable) {
    const n = m.atoms.length, A = adj(m), E = m.atoms.map(a => a.el);
    const isM = i => METALS.has(E[i]);
    const order = new Map(); m.bonds.forEach(b => { order.set(b.a + ',' + b.b, b.o); order.set(b.b + ',' + b.a, b.o); });
    const bo = (i, j) => order.get(i + ',' + j) || 0;
    // hybridisation
    const hyb = E.map((e, i) => {
      if (isM(i)) return 'M';
      const cn = A[i].length;
      if (e === 'H' || HALO.has(e)) return cn > 1 ? 'M' : 't';
      if (cn > 4) return 'M';
      let tri = 0, dbl = 0, aro = 0;
      A[i].forEach(j => { if (isM(j)) return; const o = bo(i, j); if (o >= 3) tri++; else if (o >= 2) dbl++; else if (o > 1) aro++; });
      if (tri || dbl >= 2) return 1;
      if (dbl || aro) return 2;
      return 3;
    });
    // bond orders are often missing (xyz / log / CIF): judge from the geometry as well
    for (let i = 0; i < n; i++) {
      if (hyb[i] !== 3) continue;
      const nb = A[i].filter(j => !isM(j));
      if (nb.length === 3) { const s3 = angle(m, nb[0], i, nb[1]) + angle(m, nb[1], i, nb[2]) + angle(m, nb[0], i, nb[2]); if (s3 > 352) hyb[i] = 2; }
      else if (nb.length === 2 && angle(m, nb[0], i, nb[1]) > 168) hyb[i] = 1;
      else if (nb.length === 2 && E[i] === 'C' && angle(m, nb[0], i, nb[1]) > 114) hyb[i] = 2;
    }
    // terminal O / N on an sp2 atom with a short bond (C=O, C=N drawn as single) count as sp2 too
    for (let i = 0; i < n; i++) if (hyb[i] === 3 && A[i].length === 1 && 'ON'.includes(E[i]) && sp2Like(A[i][0]) && len(sub(m.atoms[i].p, m.atoms[A[i][0]].p)) < 1.3) hyb[i] = 2;
    function sp2Like(j) { return hyb[j] === 2 || hyb[j] === 1; }
    for (let i = 0; i < n; i++) if (hyb[i] === 3 && (E[i] === 'N' || E[i] === 'O') && A[i].filter(j => !isM(j)).length <= 3 && A[i].some(j => hyb[j] === 2 || hyb[j] === 1)) hyb[i] = 2;
    const sp2 = i => hyb[i] === 2 || hyb[i] === 1;
    // shortest path a->b not using edge a-b, through atoms passing `ok`, at most maxLen bonds
    function path(a, b, ok, maxLen, avoid = -1) {
      const prev = new Map([[a, -1]]); let fr = [a];
      for (let d = 1; d <= maxLen && fr.length; d++) {
        const nx = [];
        for (const x of fr) for (const y of A[x]) {
          if (x === a && y === b) continue;
          if (y === avoid || prev.has(y)) continue;
          if (y !== b && !ok(y)) continue;
          prev.set(y, x);
          if (y === b) { const p = [b]; let c = x; while (c !== -1) { p.push(c); c = prev.get(c); } return p; }
          nx.push(y);
        }
        fr = nx;
      }
      return null;
    }
    const notM = y => !isM(y);
    const conjRing = (a, b, maxLen) => sp2(a) && sp2(b) ? path(a, b, y => sp2(y) && notM(y), maxLen) : null;
    const terms = { bonds: [], angles: [], imps: [], tors: [] };
    // bonds
    for (const b of m.bonds) {
      const i = b.a, j = b.b, cur = len(sub(m.atoms[i].p, m.atoms[j].p));
      let r0, tol = 0.05, k = 300;
      if (isM(i) || isM(j)) {
        const ideal = idealBond(E[i], E[j], 1);
        r0 = cur > 0.8 * ideal && cur < 1.3 * ideal ? cur : ideal; tol = 0.1; k = 100;
      } else {
        let o = b.o;
        if (o >= 1 && o < 3 && conjRing(i, j, 24)) { o = 1.5; tol = 0.08; }
        r0 = idealBond(E[i], E[j], o);
        if (o === 1 && sp2(i) && sp2(j) && E[i] !== 'H' && E[j] !== 'H') r0 *= 0.97;
        if (E[i] === 'H' || E[j] === 'H') tol = 0.03;
      }
      if (Math.abs(cur - r0) > 2 * tol) tol = 0; // clearly broken: repair fully
      terms.bonds.push([i, j, r0, tol, k]);
    }
    // angles
    for (let j = 0; j < n; j++) {
      const nb = A[j]; if (nb.length < 2) continue;
      const pairs = [];
      for (let x = 0; x < nb.length; x++) for (let y = x + 1; y < nb.length; y++) pairs.push([nb[x], nb[y]]);
      if (hyb[j] === 'M') {
        const cn = nb.length, cur = pairs.map(([i, k]) => angle(m, i, j, k));
        const set = cn === 2 ? [180] : cn === 3 ? (Math.max(...cur) > 150 ? [90, 180] : [120]) : cn === 4 ? (Math.max(...cur) > 145 ? [90, 180] : [109.47]) : cn === 5 ? [90, 120, 180] : [90, 180];
        pairs.forEach(([i, k], q) => { const t0 = set.reduce((a, b) => Math.abs(b - cur[q]) < Math.abs(a - cur[q]) ? b : a); terms.angles.push([i, j, k, t0, 10, 0.004]); });
        continue;
      }
      const ringAng = pairs.map(([i, k]) => {
        if (isM(i) || isM(k)) return null;
        const p = path(i, k, notM, 4, j); if (!p) return null;
        const ring = [j, ...p], sz = ring.length;
        if (sz === 3) return 60;
        if (sz === 4) return sp2(j) ? 90 : 88.5;
        if (sz === 5) {
          if (ring.every(sp2)) {
            if (RING5[E[j]]) return RING5[E[j]];
            const sp = ring.filter(a => RING5[E[a]]);
            return (540 - sp.reduce((s_, a) => s_ + RING5[E[a]], 0)) / (5 - sp.length);
          }
          return sp2(j) ? 109 : 104.5;
        }
        if (sz === 6) return sp2(j) ? 120 : 111;
        return null;
      });
      const base = hyb[j] === 1 ? 180 : hyb[j] === 2 ? 120 : ({ N: 107, O: 105, S: 98, Se: 96, P: 100 }[E[j]] || 109.47);
      const free = pairs.length - ringAng.filter(v => v !== null).length;
      pairs.forEach(([i, k], q) => {
        let t0 = ringAng[q];
        if (t0 === null) {
          if (hyb[j] === 2 && nb.length === 3) { const used = ringAng.reduce((s_, v) => s_ + (v || 0), 0); t0 = free ? (360 - used) / free : 120; }
          else t0 = base;
        }
        const tl = ringAng[q] !== null ? 5 : hyb[j] === 2 ? 8 : 6;
        const broken = Math.abs(angle(m, i, j, k) - t0) > Math.max(12, 2 * tl);
        terms.angles.push([i, j, k, t0, broken ? 0 : tl, 0.03]);
      });
    }
    // out-of-plane for sp2 centres with three neighbours (keeps every sp2 centre locally flat; does not flatten a saddled ring)
    // UFF-style: each substituent's height above the plane of the centre and the other two
    const P0 = m.atoms.map(a => a.p);
    for (let j = 0; j < n; j++) if (hyb[j] === 2 && A[j].length === 3) {
      const [a, b, c] = A[j];
      for (const [x, y, z] of [[a, b, c], [b, a, c], [c, a, b]]) {
        const h0 = Math.abs(oopH(P0[x], P0[j], P0[y], P0[z]));
        terms.imps.push([x, j, y, z, h0 > 0.25 ? 0 : 0.1]);
      }
    }
    // torsions: double bonds and small conjugated rings -> planar; sp3-sp3 chains -> weak staggering
    for (const b of m.bonds) {
      const j = b.a, k = b.b;
      if (isM(j) || isM(k) || A[j].length < 2 || A[k].length < 2) continue;
      let kind = 0, ringSet = null;
      const small = sp2(j) && sp2(k) ? conjRing(j, k, 5) : null;
      if (sp2(j) && sp2(k) && b.o >= 2 && b.o < 3 && !path(j, k, notM, 30)) kind = 2;      // acyclic double bond: all substituents
      else if (small) { kind = 2; ringSet = new Set(small); }                              // small conjugated ring: endocyclic only
      else if (hyb[j] === 3 && hyb[k] === 3 && b.o === 1 && !path(j, k, notM, 30)) kind = 3;
      if (!kind) continue;
      for (const i of A[j]) if (i !== k && !isM(i) && (!ringSet || ringSet.has(i)))
        for (const l of A[k]) if (l !== j && !isM(l) && l !== i && (!ringSet || ringSet.has(l))) {
          const dv = torDev(dihedral(m, i, j, k, l), kind);
          terms.tors.push([i, j, k, l, kind, kind === 2 ? (dv > 25 ? 0 : 12) : (dv > 40 ? 0 : 20), small]);
        }
    }
    // repair region: atoms in clearly broken terms, plus their neighbours -> ideal values there
    // a broken term that involves H only frees the H (e.g. short X-ray C-H bonds): the heavy-atom framework stays as it is
    const reg = new Set();
    const mark = ids => { const hs = ids.filter(x => E[x] === 'H'); (hs.length ? hs : ids).forEach(x => reg.add(x)); };
    terms.bonds.forEach(t => { if (t[3] === 0) mark([t[0], t[1]]); });
    terms.angles.forEach(t => { if (t[4] === 0) [t[0], t[1], t[2]].forEach(x => reg.add(x)); });
    terms.imps.forEach(t => { if (t[4] === 0) [t[0], t[1], t[2], t[3]].forEach(x => reg.add(x)); });
    terms.tors.forEach(t => { if (t[5] === 0) [t[1], t[2]].forEach(x => reg.add(x)); });
    [...reg].forEach(i => { if (E[i] !== 'H') A[i].forEach(j => { if (!isM(j)) reg.add(j); }); });
    // a small aromatic ring touched by the repair is repaired as a whole
    terms.tors.forEach(t => { if (t[6] && t[6].some(x => reg.has(x))) t[6].forEach(x => reg.add(x)); });
    if (reg.size) {
      terms.bonds.forEach(t => { if (!isM(t[0]) && !isM(t[1]) && ((reg.has(t[0]) && reg.has(t[1])) || (E[t[0]] === 'H' && reg.has(t[0])) || (E[t[1]] === 'H' && reg.has(t[1])))) t[3] = 0; });
      terms.angles.forEach(t => { if (hyb[t[1]] !== 'M' && (reg.has(t[1]) || (E[t[0]] === 'H' && reg.has(t[0])) || (E[t[2]] === 'H' && reg.has(t[2])))) t[4] = 0; });
      terms.imps.forEach(t => { if (reg.has(t[1])) t[4] = 0; });
      terms.tors.forEach(t => { if (reg.has(t[1]) && reg.has(t[2])) t[5] = 0; });
    }
    // shape keepers: every torsion around a ring bond (macrocycles included) is held near its current value,
    // so clashes are relieved by rotating acyclic bonds (e.g. meso-aryl) rather than ruffling/saddling the ring
    terms.keep = [];
    for (const b of m.bonds) {
      const j = b.a, k = b.b;
      if (isM(j) || isM(k) || (reg.has(j) && reg.has(k)) || A[j].length < 2 || A[k].length < 2) continue;
      if (!path(j, k, notM, 30)) continue;
      for (const i of A[j]) if (i !== k && !isM(i)) for (const l of A[k]) if (l !== j && l !== i && !isM(l)) terms.keep.push([i, j, k, l, dihedral(m, i, j, k, l)]);
    }
    // non-bonded repulsion (1-4 and beyond; 1-4 halved)
    const near = new Map();
    for (let i = 0; i < n; i++) { for (const j of A[i]) { near.set(i + ',' + j, 0); for (const k of A[j]) if (k !== i) { near.set(i + ',' + k, 0); for (const l of A[k]) if (l !== j && l !== i && !near.has(i + ',' + l)) near.set(i + ',' + l, 0.5); } } }
    const vdw = E.map(e => el(e).rcov + 0.85);
    const mov = movable ? new Uint8Array(n).fill(0) : new Uint8Array(n).fill(1);
    if (movable) movable.forEach(i => { mov[i] = 1; });
    const ghost = new Uint8Array(n); E.forEach((e, i) => { if (GHOST(e)) { ghost[i] = 1; mov[i] = 0; } if (m.atoms[i].fz) mov[i] = 0; });
    return { n, terms, near, vdw, mov, hyb, ghost, X0: m.atoms.map(a => a.p.slice()), region: reg };
  }

  function ffEnergyGrad(ff, X, G) {
    let Etot = 0;
    const { terms } = ff;
    // bonds (analytic)
    for (const [i, j, r0, tol, k] of terms.bonds) {
      const dx = X[j][0] - X[i][0], dy = X[j][1] - X[i][1], dz = X[j][2] - X[i][2], r = Math.hypot(dx, dy, dz) || 1e-9;
      const d = r - r0, ex = Math.abs(d) > tol ? d - Math.sign(d) * tol : 0;
      if (!ex) continue;
      Etot += k * ex * ex; const f = 2 * k * ex / r;
      G[i][0] -= f * dx; G[i][1] -= f * dy; G[i][2] -= f * dz; G[j][0] += f * dx; G[j][1] += f * dy; G[j][2] += f * dz;
    }
    // generic small terms with numerical gradients
    const num = (ids, fn) => {
      const e0 = fn(); if (e0 === 0) return 0;
      const h = 1e-5;
      for (const a of ids) for (let c = 0; c < 3; c++) {
        const v = X[a][c]; X[a][c] = v + h; const ep = fn(); X[a][c] = v - h; const em = fn(); X[a][c] = v;
        G[a][c] += (ep - em) / (2 * h);
      }
      return e0;
    };
    for (const t of terms.angles) {
      const [i, j, k, t0, tol, kk] = t;
      Etot += num([i, j, k], () => { const d = angle3(X[i], X[j], X[k]) - t0, ex = Math.abs(d) > tol ? Math.abs(d) - tol : 0; return kk * ex * ex; });
    }
    for (const [x, j, y, z, tol] of terms.imps) {
      Etot += num([x, j, y, z], () => { const h = Math.abs(oopH(X[x], X[j], X[y], X[z])), ex = h > tol ? h - tol : 0; return 40 * ex * ex; });
    }
    for (const [i, j, k, l, kind, tol] of terms.tors) {
      Etot += num([i, j, k, l], () => { const dv = torDev(dihed4(X[i], X[j], X[k], X[l]), kind), ex = dv > tol ? dv - tol : 0; return (kind === 2 ? 0.006 : 0.0015) * ex * ex; });
    }
    for (const [i, j, k, l, p0] of terms.keep) {
      Etot += num([i, j, k, l], () => { let d = dihed4(X[i], X[j], X[k], X[l]) - p0; d -= 360 * Math.round(d / 360); return 0.004 * d * d; });
    }
    // weak tether to the starting geometry: repairs move the atoms that are wrong, not their neighbours
    const n = ff.n, kt = 0.3;
    for (let i = 0; i < n; i++) { if (ff.region.has(i)) continue; const d = sub(X[i], ff.X0[i]); Etot += kt * dot(d, d); G[i][0] += 2 * kt * d[0]; G[i][1] += 2 * kt * d[1]; G[i][2] += 2 * kt * d[2]; }
    // repulsion (analytic)
    const R_ = ff.real || (ff.real = [...Array(n).keys()].filter(i => !ff.ghost[i]));
    for (let ii = 0; ii < R_.length; ii++) for (let jj = ii + 1; jj < R_.length; jj++) {
      const i = R_[ii], j = R_[jj];
      const sc = ff.near.get(i + ',' + j); if (sc === 0) continue;
      const r0 = 0.75 * (ff.vdw[i] + ff.vdw[j]);
      const dx = X[j][0] - X[i][0]; if (dx > r0 || dx < -r0) continue;
      const dy = X[j][1] - X[i][1], dz = X[j][2] - X[i][2], r = Math.hypot(dx, dy, dz);
      if (r >= r0 || r < 1e-6) continue;
      const k = 20 * (sc === 0.5 ? 0.5 : 1), d = r - r0;
      Etot += k * d * d; const f = 2 * k * d / r;
      G[i][0] -= f * dx; G[i][1] -= f * dy; G[i][2] -= f * dz; G[j][0] += f * dx; G[j][1] += f * dy; G[j][2] += f * dz;
    }
    return Etot;
  }

  // FIRE minimiser; call step(k) repeatedly (lets the UI animate). movable: atom indices allowed to move (null = all)
  function cleanStart(m, movable = null) {
    const ff = buildFF(m, movable), n = ff.n;
    const X = m.atoms.map(a => a.p.slice()), Vv = X.map(() => [0, 0, 0]);
    let dt = 0.02, alpha = 0.1, npos = 0, it = 0, last = { E: 0, fmax: 0 };
    const start = X.map(p => p.slice());
    function step(k) {
      for (let s_ = 0; s_ < k; s_++, it++) {
        const G = X.map(() => [0, 0, 0]);
        const E = ffEnergyGrad(ff, X, G);
        let fmax = 0, P = 0, vn = 0, fn = 0;
        for (let i = 0; i < n; i++) {
          if (!ff.mov[i]) { G[i] = [0, 0, 0]; Vv[i] = [0, 0, 0]; continue; }
          for (let c = 0; c < 3; c++) { const F = -G[i][c]; P += F * Vv[i][c]; vn += Vv[i][c] ** 2; fn += F * F; }
          fmax = Math.max(fmax, Math.hypot(G[i][0], G[i][1], G[i][2]));
        }
        last = { E, fmax };
        if (fmax < 0.02) return { done: true, ...last, it };
        vn = Math.sqrt(vn); fn = Math.sqrt(fn) || 1;
        if (P > 0) {
          for (let i = 0; i < n; i++) for (let c = 0; c < 3; c++) Vv[i][c] = (1 - alpha) * Vv[i][c] + alpha * vn * (-G[i][c]) / fn;
          if (++npos > 5) { dt = Math.min(dt * 1.1, 0.12); alpha *= 0.99; }
        } else { for (const v of Vv) v[0] = v[1] = v[2] = 0; dt *= 0.5; alpha = 0.1; npos = 0; }
        for (let i = 0; i < n; i++) {
          if (!ff.mov[i]) continue;
          for (let c = 0; c < 3; c++) Vv[i][c] += -G[i][c] * dt;
          let dx = Vv[i][0] * dt, dy = Vv[i][1] * dt, dz = Vv[i][2] * dt; const st = Math.hypot(dx, dy, dz);
          if (st > 0.05) { dx *= 0.05 / st; dy *= 0.05 / st; dz *= 0.05 / st; }
          X[i][0] += dx; X[i][1] += dy; X[i][2] += dz;
        }
        if (it > 3000) return { done: true, ...last, it };
      }
      return { done: false, ...last, it };
    }
    function apply() { m.atoms.forEach((a, i) => { a.p = X[i].slice(); }); }
    function maxShift() { let s_ = 0; X.forEach((p, i) => { s_ = Math.max(s_, len(sub(p, start[i]))); }); return s_; }
    return { step, apply, maxShift, ff };
  }
  function clean(m, movable = null) { const c = cleanStart(m, movable); let r; do { r = c.step(200); } while (!r.done); c.apply(); return { ...r, maxShift: c.maxShift() }; }

  // ---------- file parsing ----------
  function cleanName(tok) {
    let s = String(tok).split(/[-(]/)[0];
    if (/^\d+$/.test(s)) return (ELEM[+s] || ELEM[0]).sym;
    s = s.replace(/[^A-Za-z]/g, '');
    if (!s) return 'X';
    const cand2 = s.slice(0, 2), cand1 = s.slice(0, 1);
    if (s.length >= 2 && BYSYM[cand2.toLowerCase()] && cand2[1] === cand2[1].toLowerCase()) return BYSYM[cand2.toLowerCase()].sym;
    if (BYSYM[s.toLowerCase()]) return BYSYM[s.toLowerCase()].sym;
    if (BYSYM[cand1.toLowerCase()]) return BYSYM[cand1.toLowerCase()].sym;
    return 'X';
  }
  const isNum = s => /^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$/.test(s);
  const num = s => parseFloat(String(s).replace(/[dD]/, 'e'));
  const defaultMeta = () => ({ link0: ['%nprocshared=8', '%mem=16GB'], route: '#p opt b3lyp/6-31g(d)', title: 'Title Card Required', charge: 0, mult: 1 });
  // geom=connectivity in a route: test, add, remove (keeps other geom= options, e.g. geom=(nocrowd,connectivity))
  const GEOM_RE = /\bgeom(?:etry)?\s*=\s*(\([^)]*\)|[^\s]+)/i;
  const hasConn = route => { const g = String(route || '').match(GEOM_RE); return !!g && /\bconn/i.test(g[1]); };
  function setConn(route, on) {
    route = String(route || '');
    const g = route.match(GEOM_RE);
    const opts = g ? g[1].replace(/^\(|\)$/g, '').split(/[\s,]+/).filter(Boolean) : [];
    const rest = opts.filter(o => !/^conn/i.test(o));
    if (on) rest.push('connectivity');
    const tok = rest.length === 0 ? '' : rest.length === 1 ? 'geom=' + rest[0] : 'geom=(' + rest.join(',') + ')';
    if (g) return route.replace(g[0], tok).replace(/\s{2,}/g, ' ').trim();
    return tok ? (route.trim() + ' ' + tok).trim() : route.trim();
  }

  function zmatToCart(rows, vars) {
    const val = t => {
      if (isNum(t)) return num(t);
      let sign = 1, k = t;
      if (k[0] === '-') { sign = -1; k = k.slice(1); } else if (k[0] === '+') k = k.slice(1);
      if (vars[k] === undefined) throw new Error('未定義の変数: ' + k);
      return sign * vars[k];
    };
    const labels = [], P = [];
    const ref = t => { if (/^\d+$/.test(t)) return +t - 1; const i = labels.indexOf(t); if (i < 0) throw new Error('参照原子が不明: ' + t); return i; };
    rows.forEach((r, n) => {
      labels.push(r[0]);
      if (n === 0) { P.push([0, 0, 0]); return; }
      const a = ref(r[1]), R = val(r[2]);
      if (n === 1 || r.length < 5) { P.push(add(P[a], [0, 0, R])); return; }
      const b = ref(r[3]), th = val(r[4]) / DEG;
      let cpt, ph;
      if (r.length >= 7) { cpt = P[ref(r[5])]; ph = val(r[6]) / DEG; }
      else { const u = norm(sub(P[b], P[a])); cpt = add(P[b], anyPerp(u)); ph = 0; }
      // NeRF with chain c - b - a - x
      const bc = norm(sub(P[a], P[b]));
      let nrm = cross(sub(P[b], cpt), bc);
      nrm = len(nrm) < 1e-8 ? anyPerp(bc) : norm(nrm);
      const mvec = cross(nrm, bc);
      const d2 = [-R * Math.cos(th), R * Math.sin(th) * Math.cos(ph), R * Math.sin(th) * Math.sin(ph)];
      P.push(add(P[a], add(add(mul(bc, d2[0]), mul(mvec, d2[1])), mul(nrm, d2[2]))));
    });
    return P;
  }

  function parseGjf(text) {
    const L = text.replace(/\r/g, '').split('\n');
    let i = 0; const meta = defaultMeta(); meta.link0 = [];
    while (i < L.length && !L[i].trim()) i++;
    while (i < L.length && L[i].trim().startsWith('%')) meta.link0.push(L[i++].trim());
    const route = [];
    while (i < L.length && L[i].trim()) route.push(L[i++].trim());
    meta.route = route.join(' ');
    i++;
    const title = [];
    while (i < L.length && L[i].trim()) title.push(L[i++].trim());
    meta.title = title.join(' ') || 'Title';
    i++;
    const cm = (L[i++] || '').trim().split(/[\s,]+/).map(Number);
    meta.charge = cm[0] || 0; meta.mult = cm[1] || 1;
    const rows = [];
    while (i < L.length && L[i].trim()) rows.push(L[i++].trim().split(/[\s,]+/));
    i++;
    const m = empty();
    const cartesian = rows.length && rows.every(r => r.length >= 4 && r.slice(-3).every(isNum));
    if (cartesian) {
      // optional freeze code after the element: 0 = free, -1 = frozen in the optimization
      rows.forEach(r => { const a = { el: cleanName(r[0]), p: r.slice(-3).map(num) }; if (r.length === 5 && /^-\d+$/.test(r[1])) a.fz = 1; m.atoms.push(a); });
    } else {
      const vars = {};
      while (i < L.length) {
        const s = L[i].trim();
        if (!s) { if (Object.keys(vars).length) break; i++; continue; }
        if (/^(variables|constants):?$/i.test(s)) { i++; continue; }
        const t = s.split(/[\s=,]+/);
        if (t.length >= 2 && isNum(t[1])) vars[t[0]] = num(t[1]); else break;
        i++;
      }
      const P = zmatToCart(rows, vars);
      rows.forEach((r, k) => m.atoms.push({ el: cleanName(r[0]), p: P[k] }));
      m.atoms = m.atoms.filter(a => a.el !== 'X' || true);
    }
    let conn = false;
    if (hasConn(meta.route)) {
      while (i < L.length && !L[i].trim()) i++;
      let any = false;
      while (i < L.length && L[i].trim()) {
        const t = L[i].trim().split(/\s+/);
        if (!/^\d+$/.test(t[0])) break;
        const a = +t[0] - 1;
        for (let k = 1; k + 1 < t.length; k += 2) { const b = +t[k] - 1, o = num(t[k + 1]); if (b >= 0 && b < m.atoms.length && a < m.atoms.length) { setBondOrder(m, a, b, o); any = true; } }
        i++;
      }
      conn = any || rows.length > 0;
    }
    if (!conn) { perceiveBonds(m); assignBondOrders(m); }
    return { mol: m, meta };
  }
  function parseXYZ(text) {
    const L = text.replace(/\r/g, '').split('\n');
    const m = empty();
    let i = 0; while (i < L.length && !L[i].trim()) i++;
    let title = '';
    if (/^\d+$/.test((L[i] || '').trim())) {
      const n = +L[i].trim(); title = (L[i + 1] || '').trim(); i += 2;
      for (let k = 0; k < n && i < L.length; k++, i++) { const t = L[i].trim().split(/\s+/); if (t.length >= 4) m.atoms.push({ el: cleanName(t[0]), p: [num(t[1]), num(t[2]), num(t[3])] }); }
    } else {
      for (; i < L.length; i++) { const t = L[i].trim().split(/[\s,]+/); if (t.length >= 4 && t.slice(-3).every(isNum) && /^[A-Za-z]/.test(t[0])) m.atoms.push({ el: cleanName(t[0]), p: t.slice(-3).map(num) }); }
    }
    perceiveBonds(m); assignBondOrders(m);
    const meta = defaultMeta(); if (title) meta.title = title;
    return { mol: m, meta };
  }
  function parseLog(text) {
    const L = text.replace(/\r/g, '').split('\n');
    let last = -1;
    for (let i = 0; i < L.length; i++) if (/(Standard|Input) orientation:/.test(L[i])) last = i;
    if (last < 0) throw new Error('座標ブロック (Input/Standard orientation) が見つかりません');
    const m = empty();
    let i = last + 5;
    for (; i < L.length; i++) { const t = L[i].trim().split(/\s+/); if (t.length < 6 || !/^\d+$/.test(t[0])) break; m.atoms.push({ el: +t[1] === 0 ? 'Bq' : (ELEM[+t[1]] || ELEM[0]).sym, p: [num(t[3]), num(t[4]), num(t[5])] }); }
    perceiveBonds(m); assignBondOrders(m);
    const meta = defaultMeta();
    for (const s of L) { const r = s.match(/Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)/); if (r) { meta.charge = +r[1]; meta.mult = +r[2]; break; } }
    for (let k = 0; k < L.length - 1; k++) if (/^ -{10,}/.test(L[k]) && /^ #/.test(L[k + 1])) { let r = ''; let q = k + 1; while (q < L.length && !/^ -{10,}/.test(L[q])) r += L[q++].slice(1); meta.route = r.trim(); break; }
    const lk = L.filter(s => /^ %/.test(s)).slice(0, 6).map(s => s.trim()); if (lk.length) meta.link0 = lk;
    return { mol: m, meta };
  }
  function parseMol(text) {
    const L = text.replace(/\r/g, '').split('\n');
    const ci = L.findIndex(s => /V2000/.test(s));
    if (ci < 0) throw new Error('V2000 形式のみ対応しています');
    const na = +L[ci].slice(0, 3), nb = +L[ci].slice(3, 6);
    const m = empty();
    for (let k = 0; k < na; k++) { const s = L[ci + 1 + k]; m.atoms.push({ el: cleanName(s.slice(31, 34).trim()), p: [num(s.slice(0, 10)), num(s.slice(10, 20)), num(s.slice(20, 30))] }); }
    for (let k = 0; k < nb; k++) { const s = L[ci + 1 + na + k]; const a = +s.slice(0, 3) - 1, b = +s.slice(3, 6) - 1, t = +s.slice(6, 9); m.bonds.push({ a, b, o: t === 4 ? 1.5 : t }); }
    const meta = defaultMeta(); meta.title = (L[0] || '').trim() || meta.title;
    return { mol: m, meta };
  }
  function parseAuto(text, name = '') {
    const ext = (name.split('.').pop() || '').toLowerCase();
    if (['gjf', 'com', 'gjc', 'inp'].includes(ext)) return parseGjf(text);
    if (['log', 'out'].includes(ext)) return parseLog(text);
    if (['mol', 'sdf', 'mdl'].includes(ext)) return parseMol(text);
    if (ext === 'xyz') return parseXYZ(text);
    if (/orientation:/.test(text)) return parseLog(text);
    if (/V2000/.test(text)) return parseMol(text);
    const first = text.trim().split('\n')[0].trim();
    if (/^[%#]/.test(first)) return parseGjf(text);
    return parseXYZ(text);
  }

  // ---------- writers ----------
  const f = (x, w, d) => x.toFixed(d).padStart(w);
  const ordStr = o => o.toFixed(1);
  function writeGjf(m, meta) {
    const out = [];
    (meta.link0 || []).filter(s => s.trim()).forEach(s => out.push(s.trim()));
    out.push(meta.route.trim() || '#', '', meta.title.trim() || 'Title', '', `${meta.charge} ${meta.mult}`);
    const flags = m.atoms.some(a => a.fz); // GaussView style: " C  -1  x y z" when any atom is frozen
    m.atoms.forEach(a => out.push(flags
      ? ' ' + a.el.padEnd(16) + (a.fz ? '-1' : ' 0').padStart(3) + f(a.p[0], 14, 8) + f(a.p[1], 14, 8) + f(a.p[2], 14, 8)
      : ' ' + a.el.padEnd(16) + f(a.p[0], 14, 8) + f(a.p[1], 14, 8) + f(a.p[2], 14, 8)));
    out.push('');
    if (hasConn(meta.route)) {
      m.atoms.forEach((a, i) => {
        const parts = [' ' + (i + 1)];
        m.bonds.filter(b => Math.min(b.a, b.b) === i).sort((x, y) => Math.max(x.a, x.b) - Math.max(y.a, y.b))
          .forEach(b => parts.push((Math.max(b.a, b.b) + 1) + ' ' + ordStr(b.o)));
        out.push(parts.join(' '));
      });
      out.push('');
    }
    out.push('');
    return out.join('\n');
  }
  function writeXYZ(m, title = '') {
    return [String(m.atoms.length), title, ...m.atoms.map(a => a.el.padEnd(3) + f(a.p[0], 14, 8) + f(a.p[1], 14, 8) + f(a.p[2], 14, 8))].join('\n') + '\n';
  }
  function writeMol(m, title = '') {
    const p3 = (x) => String(x).padStart(3);
    const out = [title, '  Kumitate', '', p3(m.atoms.length) + p3(m.bonds.length) + '  0  0  0  0  0  0  0  0999 V2000'];
    m.atoms.forEach(a => out.push(f(a.p[0], 10, 4) + f(a.p[1], 10, 4) + f(a.p[2], 10, 4) + ' ' + a.el.padEnd(3) + ' 0  0  0  0  0  0  0  0  0  0  0  0'));
    m.bonds.forEach(b => out.push(p3(b.a + 1) + p3(b.b + 1) + p3(b.o === 1.5 ? 4 : Math.round(b.o)) + '  0'));
    out.push('M  END');
    return out.join('\n') + '\n';
  }

  // ---------- point group ----------
  function jacobi(A) {
    const a = A.map(r => r.slice()); let V = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    for (let sweep = 0; sweep < 50; sweep++) {
      let off = a[0][1] ** 2 + a[0][2] ** 2 + a[1][2] ** 2;
      if (off < 1e-22) break;
      for (let p = 0; p < 2; p++) for (let q = p + 1; q < 3; q++) {
        if (Math.abs(a[p][q]) < 1e-15) continue;
        const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        const J = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]; J[p][p] = c; J[q][q] = c; J[p][q] = s; J[q][p] = -s;
        const na = mm(mT(J), mm(a, J)); for (let r = 0; r < 3; r++) for (let k = 0; k < 3; k++) a[r][k] = na[r][k];
        V = mm(V, J);
      }
    }
    const vals = [a[0][0], a[1][1], a[2][2]];
    const vecs = [0, 1, 2].map(k => [V[0][k], V[1][k], V[2][k]]);
    const idx = [0, 1, 2].sort((x, y) => vals[x] - vals[y]);
    return { vals: idx.map(k => vals[k]), vecs: idx.map(k => vecs[k]) };
  }
  const reflMat = n => [0, 1, 2].map(i => [0, 1, 2].map(j => (i === j ? 1 : 0) - 2 * n[i] * n[j]));
  const IDM = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  const INV = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
  const impMat = (n, th) => mm(reflMat(n), rotMat(n, th));
  const EXPECT = { C1: 1, Cs: 2, Ci: 2, T: 12, Td: 24, Th: 24, O: 24, Oh: 48, I: 60, Ih: 120 };
  function expectedOrder(pg) {
    if (EXPECT[pg]) return EXPECT[pg];
    const r = pg.match(/^([CDS])(\d+)([hvd]?)$/); if (!r) return 0;
    const n = +r[2];
    if (r[1] === 'S') return n;
    if (r[1] === 'C') return r[3] ? 2 * n : n;
    return r[3] ? 4 * n : 2 * n;
  }

  function centered(m) {
    let M = 0, c = [0, 0, 0];
    for (const a of m.atoms) { const w = el(a.el).mass || 1; M += w; c = add(c, mul(a.p, w)); }
    c = mul(c, 1 / M);
    return { com: c, X: m.atoms.map(a => sub(a.p, c)), E: m.atoms.map(a => a.el), W: m.atoms.map(a => el(a.el).mass || 1) };
  }
  function makeTester(X, E, tol) {
    const byEl = {}; E.forEach((e, i) => { (byEl[e] = byEl[e] || []).push(i); });
    const perm = new Int32Array(X.length);
    return function test(M, wantPerm, wantErr) {
      let err = 0;
      for (let i = 0; i < X.length; i++) {
        const y = mv(M, X[i]); let ok = -1, bd = tol;
        for (const j of byEl[E[i]]) { const d = Math.hypot(y[0] - X[j][0], y[1] - X[j][1], y[2] - X[j][2]); if (d < bd) { bd = d; ok = j; } }
        if (ok < 0) return null;
        perm[i] = ok; err += bd * bd;
      }
      if (wantErr) return Math.sqrt(err / X.length) + 1e-12;
      return wantPerm ? Array.from(perm) : true;
    };
  }

  // symmetry is decided by the real atoms; ghost atoms are carried along
  function realPart(m) {
    const idx = m.atoms.map((a, i) => GHOST(a.el) ? -1 : i).filter(i => i >= 0);
    if (idx.length === m.atoms.length) return null;
    const map = new Map(idx.map((i, k) => [i, k]));
    return { idx, m: { atoms: idx.map(i => m.atoms[i]), bonds: m.bonds.filter(b => map.has(b.a) && map.has(b.b)).map(b => ({ a: map.get(b.a), b: map.get(b.b), o: b.o })) } };
  }
  function analyze(m, tol = 0.1) {
    const rp = realPart(m); if (rp) return analyze(rp.m, tol);
    const n = m.atoms.length;
    if (n === 0) return { pg: '—', ops: [] };
    if (n === 1) return { pg: 'Kh', ops: [IDM], linear: true, atomic: true };
    const { com, X, E, W } = centered(m);
    const test = makeTester(X, E, tol);
    // inertia
    const I = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    X.forEach((x, k) => { const w = W[k], r2 = dot(x, x); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) I[i][j] += w * ((i === j ? r2 : 0) - x[i] * x[j]); });
    const { vecs } = jacobi(I);
    // linear?
    const axis0 = vecs[0];
    const linear = X.every(x => len(sub(x, mul(axis0, dot(x, axis0)))) < tol);
    if (linear) {
      const inv = !!test(INV);
      return { pg: inv ? 'D∞h' : 'C∞v', linear: true, axis: axis0, inversion: inv, com, ops: [], consistent: true };
    }
    // symmetry-equivalent-atom classes (element + distance from centre)
    const classes = [];
    X.forEach((x, i) => {
      const r = len(x);
      const c = classes.find(c => c.el === E[i] && Math.abs(c.r - r) < tol);
      if (c) c.idx.push(i); else classes.push({ el: E[i], r, idx: [i] });
    });
    classes.sort((a, b) => a.idx.length - b.idx.length);
    const axes = [];
    const pushAx = (v, lst = axes) => {
      const l = len(v); if (l < 1e-6) return;
      const u = mul(v, 1 / l);
      if (lst.some(a => Math.abs(dot(a, u)) > 0.9995)) return;
      lst.push(u);
    };
    vecs.forEach(v => pushAx(v));
    X.forEach(x => { if (len(x) > tol) pushAx(x); });
    const planesC = [];
    vecs.forEach(v => pushAx(v, planesC));
    let budget = 6000;
    for (const c of classes) {
      const id = c.idx; if (id.length < 2 || id.length > 60) continue;
      for (let a = 0; a < id.length && budget > 0; a++) for (let b = a + 1; b < id.length; b++) {
        const xa = X[id[a]], xb = X[id[b]];
        const mid = mul(add(xa, xb), 0.5); if (len(mid) > tol) pushAx(mid);
        const cr = cross(xa, xb); if (len(cr) > tol * Math.max(len(xa), 0.5)) pushAx(cr);
        pushAx(sub(xa, xb), planesC);
        budget--;
      }
    }
    // face normals from triples (all triples for small classes, local triples for large ones)
    for (const c of classes) {
      const id = c.idx; if (id.length < 3) continue;
      let cut = Infinity;
      if (id.length > 16) { let dmin = Infinity; for (let a = 0; a < id.length; a++) for (let b = a + 1; b < id.length; b++) dmin = Math.min(dmin, len(sub(X[id[a]], X[id[b]]))); cut = dmin * 1.8; }
      if (id.length > 120) continue;
      for (let a = 0; a < id.length; a++) for (let b = a + 1; b < id.length; b++) {
        if (len(sub(X[id[a]], X[id[b]])) > cut) continue;
        for (let k = b + 1; k < id.length; k++) {
          if (len(sub(X[id[a]], X[id[k]])) > cut || len(sub(X[id[b]], X[id[k]])) > cut) continue;
          pushAx(cross(sub(X[id[b]], X[id[a]]), sub(X[id[k]], X[id[a]])));
        }
      }
      if (axes.length > 4000) break;
    }
    // proper rotations
    // loose pass gives a permutation, from which the element is refined, then checked with tol
    const loose = makeTester(X, E, tol * 2.5);
    const refine = (perm, wantAxis) => {
      const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
      for (let i = 0; i < X.length; i++) { const d = sub(X[perm[i]], X[i]); for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += d[a] * d[b]; }
      const { vecs } = jacobi(S);
      return wantAxis ? vecs[0] : vecs[2];
    };
    const found = [];
    for (const u0 of axes) {
      let best = 0, e = 0, bu = u0;
      for (let k = 2; k <= 8; k++) {
        const perm = loose(rotMat(u0, 2 * Math.PI / k), true);
        if (!perm) continue;
        let u = refine(perm, true); if (dot(u, u0) < 0) u = mul(u, -1);
        if (Math.abs(dot(u, u0)) < 0.9) u = u0;
        const r = test(rotMat(u, 2 * Math.PI / k), false, true) || test(rotMat(u0, 2 * Math.PI / k), false, true);
        if (r) { best = k; e = r; bu = test(rotMat(u, 2 * Math.PI / k)) ? u : u0; }
      }
      if (best) found.push({ u: bu, n: best, e });
    }
    // merge near-duplicate axes (noisy structures), keeping the highest order / best fit
    found.sort((p, q) => q.n - p.n || p.e - q.e);
    const rot = [];
    for (const f of found) if (!rot.some(r => Math.abs(dot(r.u, f.u)) > 0.99)) rot.push(f);
    for (const r of rot) {
      const imp = [];
      for (const s of [2 * r.n, r.n]) if (s > 2 && test(impMat(r.u, 2 * Math.PI / s))) imp.push(s);
      r.s = imp.length ? Math.max(...imp) : 0;
    }
    // mirror planes
    rot.forEach(r => { pushAx(r.u, planesC); X.forEach(x => { const c = cross(r.u, x); if (len(c) > tol) pushAx(c, planesC); }); });
    const mfound = planesC.map(n0 => {
      const perm = loose(reflMat(n0), true); if (!perm) return { e: 0 };
      let nv = refine(perm, false); if (perm.every((p, i) => p === i) || Math.abs(dot(nv, n0)) < 0.9) nv = n0;
      const e1 = test(reflMat(nv), false, true), e0 = test(reflMat(n0), false, true);
      return e1 && (!e0 || e1 <= e0) ? { u: nv, e: e1 } : { u: n0, e: e0 };
    }).filter(q => q.e).sort((p, q) => p.e - q.e);
    const mirrors = [];
    for (const q of mfound) if (!mirrors.some(u => Math.abs(dot(u, q.u)) > 0.99)) mirrors.push(q.u);
    const inversion = !!test(INV);
    // elements implied by pairs of found elements (σ·σ' = C_k, i·C2 = σ)
    for (let a = 0; a < mirrors.length; a++) for (let b = a + 1; b < mirrors.length; b++) {
      const c = Math.abs(dot(mirrors[a], mirrors[b])), th = Math.acos(Math.min(1, c));
      if (th < 0.2) continue;
      const k = Math.round(Math.PI / th);
      if (k < 2 || Math.abs(Math.PI / th - k) > 0.08) continue;
      const u = norm(cross(mirrors[a], mirrors[b]));
      const ex = rot.find(r => Math.abs(dot(r.u, u)) > 0.99);
      if (ex) { if (ex.n < k && ex.n % k !== 0) ex.n = Math.max(ex.n, k); continue; }
      rot.push({ u, n: k, e: 0, s: 0, implied: true });
    }
    if (inversion) rot.forEach(r => { if (r.n % 2 === 0 && !mirrors.some(u => Math.abs(dot(u, r.u)) > 0.99)) mirrors.push(r.u); });
    rot.forEach(r => { if (r.implied && r.n >= 2 && test(impMat(r.u, Math.PI / r.n))) r.s = 2 * r.n; });

    // classification
    const cnt = k => rot.filter(r => r.n % k === 0).length;
    let pg = 'C1', z = null, x = null, frame = null;
    const nC3 = cnt(3), nC5 = cnt(5), nC4 = cnt(4);
    const perpTo = (u, list) => list.find(r => Math.abs(dot(r.u, u)) < 0.05);
    const orth = (v, u) => norm(sub(v, mul(u, dot(v, u))));
    if (nC3 >= 2) {
      const even = rot.filter(r => (nC4 >= 2 && nC5 < 2) ? r.n % 4 === 0 : r.n % 2 === 0);
      const A = even[0], B = A && perpTo(A.u, even.slice(1));
      if (nC5 >= 2) pg = inversion ? 'Ih' : 'I';
      else if (nC4 >= 2) pg = inversion ? 'Oh' : 'O';
      else pg = inversion ? 'Th' : (mirrors.length ? 'Td' : 'T');
      if (A && B) { const a = A.u, b = orth(B.u, a); frame = [a, b, cross(a, b)]; }
    } else if (rot.length) {
      const nmax = Math.max(...rot.map(r => r.n));
      const top = rot.filter(r => r.n === nmax);
      const principal = top.find(r => r.s === 2 * nmax) || top.find(r => mirrors.some(p => Math.abs(dot(p, r.u)) > 0.995)) || top[0];
      z = principal.u;
      const perp = rot.filter(r => r !== principal && r.n % 2 === 0 && Math.abs(dot(r.u, z)) < 0.05);
      const sh = mirrors.some(p => Math.abs(dot(p, z)) > 0.995);
      const svs = mirrors.filter(p => Math.abs(dot(p, z)) < 0.05);
      if (perp.length >= 1) { pg = sh ? `D${nmax}h` : (svs.length ? `D${nmax}d` : `D${nmax}`); x = orth(perp[0].u, z); }
      else if (sh) pg = `C${nmax}h`;
      else if (svs.length) { pg = `C${nmax}v`; x = norm(cross(orth(svs[0], z), z)); }
      else if (principal.s === 2 * nmax) pg = `S${2 * nmax}`;
      else pg = `C${nmax}`;
    } else if (mirrors.length) { pg = 'Cs'; z = mirrors[0]; }
    else if (inversion) pg = 'Ci';

    // idealised generators -> exact group
    const gens = idealGenerators(pg, z, x, frame, rot);
    const ops = gens ? closure(gens) : [IDM];
    const exp = expectedOrder(pg);
    const vt = makeTester(X, E, tol * 2);
    const consistent = !!gens && ops.length === exp && ops.every(g => vt(g));
    return { pg, ops, order: ops.length, expected: exp, consistent, rot, mirrors, inversion, com, z, x, frame };
  }
  function closure(gens) {
    const ops = [];
    const same = (A, B) => { let s = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) s += (A[i][j] - B[i][j]) ** 2; return s < 1e-6; };
    const addOp = M => { if (!ops.some(o => same(o, M))) { ops.push(M); return true; } return false; };
    addOp(IDM); gens.forEach(addOp);
    for (let k = 0; k < ops.length && ops.length <= 240; k++) for (let g = 0; g < gens.length; g++) addOp(mm(ops[k], gens[g]));
    return ops;
  }
  function idealGenerators(pg, z, x, frame, rot) {
    if (pg === 'C1') return [];
    if (pg === 'Ci') return [INV];
    if (pg === 'Cs') return [reflMat(z)];
    const r = pg.match(/^([CDS])(\d+)([hvd]?)$/);
    if (r) {
      const n = +r[2];
      if (!x) x = anyPerp(z);
      const y = cross(z, x);
      if (r[1] === 'S') return [impMat(z, 2 * Math.PI / n)];
      const g = [rotMat(z, 2 * Math.PI / n)];
      if (r[1] === 'C') { if (r[3] === 'h') g.push(reflMat(z)); if (r[3] === 'v') g.push(reflMat(y)); return g; }
      g.push(rotMat(x, Math.PI));
      if (r[3] === 'h') g.push(reflMat(z));
      if (r[3] === 'd') { const b = rotAxis(x, [0, 0, 0], z, Math.PI / (2 * n)); g.push(reflMat(norm(cross(z, b)))); }
      return g;
    }
    if (!frame) return null;
    const [a, b, c] = frame, F = v => norm(add(add(mul(a, v[0]), mul(b, v[1])), mul(c, v[2])));
    const g = [];
    if (pg[0] === 'T') { g.push(rotMat(a, Math.PI), rotMat(b, Math.PI), rotMat(F([1, 1, 1]), 2 * Math.PI / 3)); if (pg === 'Td') g.push(reflMat(F([1, -1, 0]))); if (pg === 'Th') g.push(INV); }
    else if (pg[0] === 'O') { g.push(rotMat(a, Math.PI / 2), rotMat(b, Math.PI / 2), rotMat(F([1, 1, 1]), 2 * Math.PI / 3)); if (pg === 'Oh') g.push(INV); }
    else if (pg[0] === 'I') {
      const ph = (1 + Math.sqrt(5)) / 2, c5 = rot.filter(r => r.n % 5 === 0).map(r => r.u);
      const cand = [F([0, 1, ph]), F([0, ph, 1])];
      const score = v => Math.max(...c5.map(u => Math.abs(dot(u, v))));
      const v5 = score(cand[0]) >= score(cand[1]) ? cand[0] : cand[1];
      g.push(rotMat(a, Math.PI), rotMat(b, Math.PI), rotMat(F([1, 1, 1]), 2 * Math.PI / 3), rotMat(v5, 2 * Math.PI / 5));
      if (pg === 'Ih') g.push(INV);
    }
    return g;
  }

  function symmetrize(m, tol = 0.1) {
    const rp = realPart(m);
    if (rp) { // symmetrize the real atoms; ghosts follow the same rigid shift of the centre of mass
      const sub_ = { atoms: rp.m.atoms.map(a => ({ el: a.el, p: a.p.slice() })), bonds: rp.m.bonds };
      const r = symmetrize(sub_, tol);
      rp.idx.forEach((i, k) => { m.atoms[i].p = sub_.atoms[k].p; });
      return r;
    }
    const first = analyze(m, tol);
    if (first.atomic || first.pg === 'C1' || first.pg === '—') return { pg: first.pg, changed: false, maxShift: 0 };
    const orig = m.atoms.map(a => a.p.slice());
    if (first.linear) {
      const { com, X } = centered(m), u = first.axis;
      let Y = X.map(x => mul(u, dot(x, u)));
      if (first.inversion) {
        const test = makeTester(Y, m.atoms.map(a => a.el), tol * 2);
        const perm = test(INV, true);
        if (perm) Y = Y.map((y, i) => mul(sub(y, Y[perm[i]]), 0.5));
      }
      Y.forEach((y, i) => { m.atoms[i].p = add(y, com); });
    } else {
      for (let it = 0; it < 3; it++) {
        const r = it === 0 ? first : analyze(m, tol);
        if (r.pg !== first.pg || !r.consistent) { if (it === 0) return { pg: first.pg, changed: false, error: '対称操作を確定できません（許容誤差を変えてください）' }; break; }
        const { com, X, E } = centered(m);
        const test = makeTester(X, E, tol * 2);
        const acc = X.map(() => [0, 0, 0]);
        for (const g of r.ops) {
          const perm = test(g, true);
          if (!perm) return { pg: first.pg, changed: false, error: '原子の対応付けに失敗しました' };
          const gt = mT(g);
          for (let i = 0; i < X.length; i++) acc[i] = add(acc[i], mv(gt, X[perm[i]]));
        }
        let shift = 0;
        acc.forEach((v, i) => { const np = add(mul(v, 1 / r.ops.length), com); shift = Math.max(shift, len(sub(np, m.atoms[i].p))); m.atoms[i].p = np; });
        if (shift < 1e-10) break;
      }
    }
    let maxShift = 0; m.atoms.forEach((a, i) => { maxShift = Math.max(maxShift, len(sub(a.p, orig[i]))); });
    return { pg: first.pg, changed: true, maxShift };
  }

  // ---------- Gaussian-style standard orientation ----------
  // Follows the rules Gaussian documents for its "Standard orientation": centre of nuclear charge at the
  // origin, principal axis on Z, planar C2v / D2h in the YZ plane, C2 on Y (Dn, Dnh) or a sigma_v in YZ
  // (Cnv, Dnd) chosen by the key-atom rule, and axis directions fixed by Gaussian's sign tests.
  function standardOrient(m, tol = 0.1) {
    const real = m.atoms.map((a, i) => GHOST(a.el) ? -1 : i).filter(i => i >= 0);
    if (!real.length) return { pg: '—' };
    const Zn = i => el(m.atoms[i].el).z || 0;
    let q = 0, c = [0, 0, 0]; real.forEach(i => { const w = Math.max(Zn(i), 1e-3); q += w; c = add(c, mul(m.atoms[i].p, w)); }); c = mul(c, 1 / q);
    const R = real.map(i => sub(m.atoms[i].p, c));                   // centred coordinates of real atoms
    const r = analyze(m, tol), pg = r.pg;
    // make the symmetry elements exact from the atom permutation they induce
    const tst = makeTester(R, real.map(i => m.atoms[i].el), tol * 2);
    const outer = vs => { const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; vs.forEach(v => { for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += v[a] * v[b]; }); return jacobi(S).vecs; };
    const refRot = (u, n) => {
      const perm = tst(rotMat(u, 2 * Math.PI / n), true); if (!perm) return u;
      let v = n === 2 ? outer(R.map((x, k) => add(x, R[perm[k]])))[2] : outer(R.map((x, k) => sub(R[perm[k]], x)))[0];
      return dot(v, u) < 0 ? mul(v, -1) : v;
    };
    const refMir = nv => { const perm = tst(reflMat(nv), true); if (!perm) return nv; const v = outer(R.map((x, k) => sub(x, R[perm[k]])))[2]; return dot(v, nv) < 0 ? mul(v, -1) : v; };
    if (r.rot) r.rot.forEach(t => { t.u = refRot(t.u, t.n); });
    if (r.mirrors) r.mirrors = r.mirrors.map(refMir);
    if (r.z) { const t = r.rot.find(t => Math.abs(dot(t.u, r.z)) > 0.99); if (t) r.z = t.u; }
    const onLine = (x, u) => len(sub(x, mul(u, dot(x, u)))) < tol;
    const inPlane = (x, nrm) => Math.abs(dot(x, nrm)) < tol;
    const heavy = k => m.atoms[real[k]].el !== 'H';
    // Gaussian's tests for pointing an axis: + if (1) highest-Z atoms on the axis sum positive, (2) third moment of charge, (3) sum of projections, (4) first non-zero projection
    function signOf(u) {
      const on = R.map((x, k) => k).filter(k => onLine(R[k], u));
      if (on.length) { const zmax = Math.max(...on.map(k => Zn(real[k]))); const s1 = on.filter(k => Zn(real[k]) === zmax).reduce((s_, k) => s_ + dot(R[k], u), 0); if (Math.abs(s1) > 1e-4) return Math.sign(s1); }
      const s2 = R.reduce((s_, x, k) => s_ + Zn(real[k]) * dot(x, u) ** 3, 0); if (Math.abs(s2) > 1e-3) return Math.sign(s2);
      const s3 = R.reduce((s_, x) => s_ + dot(x, u), 0); if (Math.abs(s3) > 1e-4) return Math.sign(s3);
      for (const x of R) { const p = dot(x, u); if (Math.abs(p) > 1e-4) return Math.sign(p); }
      return 1;
    }
    // key atom of a symmetric top (Z = ez): lowest-numbered atom of the key circular set
    function keyAtom(ez) {
      const sets = [];
      R.forEach((x, k) => {
        const h = dot(x, ez), rho = len(sub(x, mul(ez, h))); if (rho < tol) return;
        const e = m.atoms[real[k]].el, st = sets.find(s_ => s_.e === e && Math.abs(s_.h - h) < tol && Math.abs(s_.rho - rho) < tol);
        if (st) st.k.push(k); else sets.push({ e, h, rho, k: [k], z: Zn(real[k]) });
      });
      const cmp = (x, y) => Math.abs(x - y) < tol ? 0 : x - y;
      sets.sort((a, b) => cmp(Math.abs(a.h), Math.abs(b.h)) || ((b.h > tol) - (a.h > tol)) || cmp(a.rho, b.rho) || a.z - b.z);
      return sets.length ? Math.min(...sets[0].k) : -1;
    }
    const frameFromYZ = (ey, ez) => [norm(cross(ey, ez)), ey, ez];
    // choose, among candidate Y directions (perpendicular to ez), the one maximising the key atom's Y, then X projection
    function pickY(cands, ez) {
      const k = keyAtom(ez); if (k < 0 || !cands.length) return cands[0];
      let best = null, bs = -Infinity;
      for (const y0 of cands) for (const y of [y0, mul(y0, -1)]) {
        const [ex] = frameFromYZ(y, ez), sc = dot(R[k], y) * 1e3 + dot(R[k], ex);
        if (sc > bs + 1e-6) { bs = sc; best = y; }
      }
      return best;
    }
    let ex, ey, ez;
    const perp = (u, ref) => norm(sub(u, mul(ref, dot(u, ref))));
    const plane = (() => { // molecular plane normal if the molecule is planar
      const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; R.forEach(x => { for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += x[a] * x[b]; });
      const nrm = jacobi(S).vecs[0]; return R.every(x => inPlane(x, nrm)) ? nrm : null;
    })();
    const countOn = u => R.filter(x => onLine(x, u)).length;
    if (r.atomic || pg === 'C1' || pg === 'Ci' || pg === '—') { ex = [1, 0, 0]; ey = [0, 1, 0]; ez = [0, 0, 1]; }
    else if (r.linear) { ez = norm(r.axis); ez = mul(ez, signOf(ez)); ex = anyPerp(ez); ey = cross(ez, ex); }
    else if (pg === 'C2v') {
      ez = r.rot.find(t => t.n % 2 === 0).u; ez = mul(ez, signOf(ez));
      const sv = r.mirrors.filter(nv => Math.abs(dot(nv, ez)) < 0.05);
      let nx;
      if (plane) nx = plane;
      else { // YZ = mirror with most atoms, then most heavy atoms, then the lowest-numbered atom
        const score = nv => { const ks = R.map((x, k) => k).filter(k => inPlane(R[k], nv)); return [ks.length, ks.filter(heavy).length, -(ks.length ? Math.min(...ks) : 1e9)]; };
        nx = sv.slice().sort((a, b) => { const A = score(a), B = score(b); return B[0] - A[0] || B[1] - A[1] || B[2] - A[2]; })[0];
      }
      ey = norm(cross(ez, nx)); ey = mul(ey, signOf(ey)); ex = cross(ey, ez);
    }
    else if (/^D2[hd]?$/.test(pg)) {
      const c2 = r.rot.filter(t => t.n % 2 === 0).map(t => t.u);
      if (pg === 'D2h' && plane) { // planar D2h: plane in YZ, Z through the most atoms (then most bonds)
        const inpl = c2.filter(u => Math.abs(dot(u, plane)) < 0.05);
        const bonds = u => m.bonds.filter(b => { const ia = real.indexOf(b.a), ib = real.indexOf(b.b); return ia >= 0 && ib >= 0 && onLine(R[ia], u) && onLine(R[ib], u); }).length;
        ez = inpl.sort((a, b) => countOn(b) - countOn(a) || bonds(b) - bonds(a))[0];
        ez = mul(ez, signOf(ez)); ey = norm(cross(ez, plane)); ey = mul(ey, signOf(ey)); ex = cross(ey, ez);
      } else {
        ez = pg === 'D2d' ? r.rot.find(t => t.s === 4).u : c2.slice().sort((a, b) => countOn(b) - countOn(a))[0];
        ez = mul(ez, signOf(ez));
        const others = c2.filter(u => Math.abs(dot(u, ez)) < 0.05);
        ey = others.length ? perp(others.sort((a, b) => countOn(b) - countOn(a))[0], ez) : anyPerp(ez);
        ey = mul(ey, signOf(ey)); ex = cross(ey, ez);
      }
    }
    else if (r.frame) { // cubic / icosahedral: three perpendicular C2 (or C4) axes on X, Y, Z
      const ax = r.frame.map(u => { const t = r.rot.find(t => Math.abs(dot(t.u, u)) > 0.99); return t ? t.u : u; });
      const a0 = ax[0], a1 = perp(ax[1], a0), a2 = cross(a0, a1);
      // among the 24 equivalent frames take the one giving the lexicographically largest coordinates (atom order, z>y>x)
      let best = null, bk = null;
      for (const zc of [a0, a1, a2]) for (const sz of [1, -1]) for (const yc of [a0, a1, a2]) for (const sy of [1, -1]) {
        if (Math.abs(dot(zc, yc)) > 0.5) continue;
        const Z = mul(zc, sz), Y = mul(yc, sy), X = cross(Y, Z);
        const key = R.flatMap(x => [dot(x, Z), dot(x, Y), dot(x, X)].map(v => Math.round(v * 1e4)));
        let better = !bk; if (bk) for (let q = 0; q < key.length; q++) { if (key[q] !== bk[q]) { better = key[q] > bk[q]; break; } }
        if (better) { bk = key; best = [X, Y, Z]; }
      }
      [ex, ey, ez] = best;
    }
    else if (pg === 'Cs') {
      ez = r.mirrors[0]; ez = mul(ez, signOf(ez));
      ey = pairsY(ez) || pickY([anyPerp(ez)], ez); ex = cross(ey, ez);
    }
    else { // symmetric tops and Cn / Cnh / Sn
      ez = r.z || r.rot[0].u; ez = mul(ez, signOf(ez));
      const n = +((pg.match(/\d+/) || ['1'])[0]);
      if (/^D\d+h?$/.test(pg)) ey = pickY(r.rot.filter(t => t.n % 2 === 0 && Math.abs(dot(t.u, ez)) < 0.05).map(t => perp(t.u, ez)), ez);
      else if (/^(D\d+d|C\d+v)$/.test(pg)) ey = pickY(r.mirrors.filter(nv => Math.abs(dot(nv, ez)) < 0.05).map(nv => norm(cross(ez, nv))), ez);
      else { ey = pairsY(ez); if (!ey) { const k = keyAtom(ez); ey = k >= 0 ? perp(R[k], ez) : anyPerp(ez); } }
      ex = cross(ey, ez);
    }
    function pairsY(ez) { // rotate about Z to make as many heavy-atom pairs as possible parallel to Y
      const dirs = [];
      for (let a = 0; a < R.length; a++) for (let b = a + 1; b < R.length; b++) {
        if (!heavy(a) || !heavy(b)) continue;
        const d = sub(R[b], R[a]); if (Math.abs(dot(d, ez)) > tol || len(d) < 0.5) continue;
        dirs.push(perp(d, ez));
      }
      let best = null, bc = 0;
      for (const d of dirs) { const cnt = dirs.filter(e => Math.abs(dot(e, d)) > 0.9998).length; if (cnt > bc) { bc = cnt; best = d; } }
      if (!best) return null;
      const k = keyAtom(ez); if (k >= 0 && dot(R[k], best) < 0) best = mul(best, -1);
      return best;
    }
    // apply to every atom (ghost atoms included)
    m.atoms.forEach(a => { const d = sub(a.p, c); a.p = [dot(d, ex), dot(d, ey), dot(d, ez)].map(v => Math.abs(v) < 5e-9 ? 0 : v); });
    return { pg, center: c };
  }
  // array copy: n copies of the atoms idxs, copy k shifted by k*vec and rotated k*angle about the axis vec through the centroid
  // rigid motion of the atoms idxs: rotate by angleDeg about the axis (unit vector) through center, then shift by vec
  function moveAtoms(m, idxs, vec = [0, 0, 0], angleDeg = 0, axis = [0, 0, 1], center = [0, 0, 0]) {
    const th = angleDeg * Math.PI / 180;
    for (const i of new Set(idxs)) { const a = m.atoms[i]; a.p = add(th ? rotAxis(a.p, center, axis, th) : a.p, vec); }
  }
  // n copies of the atoms idxs; copy k is rotated by k·angleDeg about axis through center, then shifted by k·vec.
  // Without an axis the rotation is about the direction of vec through the centroid (stacked, twisted copies).
  function replicate(m, idxs, vec, n, angleDeg = 0, axis = null, center = null) {
    const F = extractFragment(m, idxs, false);
    const fz = [...new Set(idxs)].sort((a, b) => a - b).map(i => !!m.atoms[i].fz);
    const L = len(vec), u = axis || (L > 1e-9 ? mul(vec, 1 / L) : [0, 0, 1]), c = center || centroid(m, idxs);
    const added = [];
    for (let k = 1; k <= n; k++) {
      const th = k * angleDeg * Math.PI / 180, sh = mul(vec, k);
      const G = { atoms: F.atoms.map(a => ({ el: a.el, p: add(th ? rotAxis(a.p, c, u, th) : a.p, sh) })), bonds: F.bonds };
      const ids = insertFragment(m, G);
      ids.forEach((id, q) => { if (fz[q]) m.atoms[id].fz = 1; });
      added.push(...ids);
    }
    return added;
  }
  // principal axes of a set of atoms (heavy atoms when there are at least 3): normal (least spread), short and long
  // in-plane axes; each sign fixed so that its largest component is positive
  function principalAxes(m, idxs) {
    const heavy = idxs.filter(i => m.atoms[i].el !== 'H' && !GHOST(m.atoms[i].el)), use = heavy.length >= 3 ? heavy : idxs;
    const c = centroid(m, use), A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const i of use) { const d = sub(m.atoms[i].p, c); for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) A[a][b] += d[a] * d[b]; }
    const { vals, vecs } = jacobi(A);
    const fix = v => { const k = [0, 1, 2].reduce((x, y) => Math.abs(v[y]) > Math.abs(v[x]) + 1e-9 ? y : x, 0); return v[k] < 0 ? mul(v, -1) : v; };
    return { normal: fix(vecs[0]), short: fix(vecs[1]), long: fix(vecs[2]), vals, n: use.length };
  }
  // freeze flags (Gaussian Cartesian freeze code -1)
  function setFrozen(m, idxs, on) { idxs.forEach(i => { if (on) m.atoms[i].fz = 1; else delete m.atoms[i].fz; }); }
  function freezeHeavy(m) { m.atoms.forEach(a => { if (a.el !== 'H' && !GHOST(a.el)) a.fz = 1; else delete a.fz; }); }
  // rigid / improper transformation of every atom: p -> M (p - origin)
  function transform(m, M, origin = [0, 0, 0]) { m.atoms.forEach(a => { a.p = mv(M, sub(a.p, origin)).map(v => Math.abs(v) < 5e-12 ? 0 : v); }); }
  const XFORM = {
    'rx+': rotMat([1, 0, 0], Math.PI / 2), 'rx-': rotMat([1, 0, 0], -Math.PI / 2),
    'ry+': rotMat([0, 1, 0], Math.PI / 2), 'ry-': rotMat([0, 1, 0], -Math.PI / 2),
    'rz+': rotMat([0, 0, 1], Math.PI / 2), 'rz-': rotMat([0, 0, 1], -Math.PI / 2),
    inv: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]], mxy: [[1, 0, 0], [0, 1, 0], [0, 0, -1]], myz: [[-1, 0, 0], [0, 1, 0], [0, 0, 1]], mxz: [[1, 0, 0], [0, -1, 0], [0, 0, 1]],
  };
  // atom i to the origin, atom j on +Z
  function alignToZ(m, i, j) { const R = alignMat(norm(sub(m.atoms[j].p, m.atoms[i].p)), [0, 0, 1]); transform(m, R, m.atoms[i].p.slice()); }
  // put the best-fit plane of the given atoms on XY (normal along +Z) with their centroid at the origin
  // Move a plane to XY with its centroid at the origin. A plane that already lies on a Cartesian plane is only
  // turned by an axis permutation, so axes chosen by symmetrization / standard orientation stay on the axes.
  function alignPlaneXY(m, idxs) {
    const f = nicsFrame(m, idxs);
    if (![f.n, f.u, f.v].every(v => v.filter(x => Math.abs(x) === 1).length === 1)) { planeToXY(m, idxs); return; }
    m.atoms.forEach(a => { const d = sub(a.p, f.c); a.p = [dot(d, f.u), dot(d, f.v), dot(d, f.n)].map(x => Math.abs(x) < 1e-12 ? 0 : x); });
  }
  // 2D NICS grid reduced by symmetry: the full grid is made symmetric about the centroid, the point-group operations
  // that map the grid onto itself are found, and one point per orbit is kept (the one with the largest first, then
  // second grid coordinate, i.e. a half plane, quadrant or eighth). map[k] = [index of the kept point, R] gives every
  // full-grid point k as R applied to a kept point; sigma(k) = R sigma(kept) R^T. maxDev: how far the molecule is from
  // exact symmetry under those operations (A).
  function nicsGridSym(m, idxs, { plane = 'par', h = 1, step = 0.5, margin = 2, half = 4 } = {}, tol = 0.1) {
    const f = nicsFrame(m, idxs), real = m.atoms.filter(a => !GHOST(a.el));
    let A1, A2, off;
    if (plane === 'par') { A1 = f.u; A2 = f.v; off = f.n; } else { A1 = plane === 'pu' ? f.u : f.v; A2 = f.n; off = plane === 'pu' ? f.v : f.u; }
    // operations act about the centre of mass (the centre of symmetry); the grid is centred on f.c
    const an = analyze(m, tol), ops = (an.ops && an.ops.length ? an.ops : [IDM]), com = an.com || f.c;
    const reach = ax => Math.max(...real.map(a => Math.abs(dot(sub(a.p, f.c), ax)))) + margin;
    let R1 = Math.ceil(reach(A1) / step - 1e-6), R2 = plane === 'par' ? Math.ceil(reach(A2) / step - 1e-6) : Math.ceil(half / step - 1e-6);
    if (plane === 'par' && ops.some(R => Math.abs(dot(mv(R, A1), A2)) > 0.999)) R1 = R2 = Math.max(R1, R2); // C4 etc. swap the axes
    const n1 = 2 * R1 + 1, n2 = 2 * R2 + 1, N = n1 * n2;
    const res = { n1, n2, frame: f, axes: [A1, A2, off], pg: an.pg, pts: [], map: [], reps: [], nOps: 1, maxDev: 0, inexact: false };
    if (N > 200000) return res;
    const P = new Array(N);
    for (let j = 0; j < n2; j++) for (let i = 0; i < n1; i++) P[j * n1 + i] = add(add(add(f.c, mul(A1, (i - R1) * step)), mul(A2, (j - R2) * step)), mul(off, h)).map(x => Math.abs(x) < 1e-10 ? 0 : x);
    res.pts = P;
    // operations that permute the grid points: exactly (valid) or only roughly, as for a slightly distorted molecule (near)
    const valid = [], near = [];
    for (const R of ops) {
      const perm = new Int32Array(N); let err = 0;
      for (let k = 0; k < N && err < 0.05; k++) {
        const d = sub(add(com, mv(R, sub(P[k], com))), f.c);
        const x = dot(d, A1) / step + R1, y = dot(d, A2) / step + R2, z = dot(d, off) - h;
        const ix = Math.round(x), iy = Math.round(y);
        if (ix < 0 || iy < 0 || ix >= n1 || iy >= n2) { err = Infinity; break; }
        err = Math.max(err, Math.abs(z), Math.abs(x - ix) * step, Math.abs(y - iy) * step);
        perm[k] = iy * n1 + ix;
      }
      if (err < 1e-4) valid.push({ R, perm }); else if (err < 0.05) near.push({ R });
    }
    if (!valid.length) valid.push({ R: IDM, perm: Int32Array.from({ length: N }, (_, k) => k) });
    res.nOps = valid.length; res.inexact = valid.length === 1 && near.length > 0;
    // how exactly the molecule follows these operations
    for (const { R } of [...valid, ...near]) for (const a of real) {
      const q = add(com, mv(R, sub(a.p, com)));
      let best = Infinity; for (const b of real) if (b.el === a.el) best = Math.min(best, len(sub(b.p, q)));
      res.maxDev = Math.max(res.maxDev, best);
    }
    // orbits
    const key = k => [k % n1, Math.floor(k / n1)];
    const seen = new Uint8Array(N);
    for (let k = 0; k < N; k++) {
      if (seen[k]) continue;
      const orb = [...new Set(valid.map(o => o.perm[k]))];
      let r = orb[0];
      for (const q of orb) { const [a, b] = key(q), [c, d] = key(r); if (a > c || (a === c && b > d)) r = q; }
      res.reps.push(r);
      for (const q of orb) { seen[q] = 1; const o = valid.find(v => v.perm[r] === q); res.map[q] = [r, o.R]; }
    }
    res.reps.sort((a, b) => a - b);
    return res;
  }
  function planeToXY(m, idxs) {
    const c = centroid(m, idxs), nz = ringNormal(m, idxs);
    let ex = sub(m.atoms[idxs[0]].p, c); ex = norm(sub(ex, mul(nz, dot(ex, nz)))); if (len(ex) < 0.5) ex = anyPerp(nz);
    const ey = cross(nz, ex);
    m.atoms.forEach(a => { const d = sub(a.p, c); a.p = [dot(d, ex), dot(d, ey), dot(d, nz)]; });
  }

  return {
    standardOrient, planeToXY, alignPlaneXY, nicsGridSym, transform, XFORM, alignToZ, setFrozen, freezeHeavy, replicate, moveAtoms, principalAxes,
    ELEM, el, idealBond, VALENCE, METALS, GEOMS, DEFAULT_GEOM, FRAGS, fragByKey, elementFragment,
    vec: { add, sub, mul, dot, cross, len, norm, rotAxis, rotMat, mv, mm, mT, alignMat, anyPerp },
    GHOST, centroid, ringNormal, addAtomAt, rings, nicsFrame, nicsScanPoints, nicsLinePoints, nicsGridPoints,
    clone, empty, nbrs, adj, findBond, setBondOrder, perceiveBonds, assignBondOrders, deleteAtoms, formula,
    dist, angle, dihedral, side, setDistance, setAngle, setDihedral,
    placeFragment, attachFragment, fusableEdge, fusableEdges, fuseFragment, extractFragment, insertFragment, component, branch, cutAndCap, addHydrogens, removeHydrogens, rehydrogenate, setElement, setHydrogens,
    parseGjf, parseXYZ, parseLog, parseMol, parseAuto, writeGjf, writeXYZ, writeMol, defaultMeta, hasConn, setConn,
    analyze, symmetrize, expectedOrder, jacobi, clean, cleanStart, buildFF, _eg: ffEnergyGrad,
  };
})();
if (typeof module !== 'undefined') module.exports = Core;
