/* Kumitate CIF reader: tokenizer, cell/symmetry, molecule completion, disorder (PART) selection. */
const CIF = (() => {
  'use strict';
  const C = (typeof Core !== 'undefined') ? Core : require('./core.js');
  const V = C.vec;

  // ---------- tokenizer / parser ----------
  function tokenize(text) {
    const L = text.replace(/\r\n?/g, '\n').split('\n'), out = [];
    for (let i = 0; i < L.length; i++) {
      const line = L[i];
      if (line.startsWith(';')) { // multi-line text field
        const buf = [line.slice(1)];
        while (++i < L.length && !L[i].startsWith(';')) buf.push(L[i]);
        out.push({ v: buf.join('\n'), q: true }); continue;
      }
      let k = 0;
      while (k < line.length) {
        const ch = line[k];
        if (ch === ' ' || ch === '\t') { k++; continue; }
        if (ch === '#') break;
        if (ch === "'" || ch === '"') { // quote ends at the same quote followed by whitespace/end
          let j = k + 1;
          while (j < line.length && !(line[j] === ch && (j + 1 === line.length || /\s/.test(line[j + 1])))) j++;
          out.push({ v: line.slice(k + 1, j), q: true }); k = j + 1; continue;
        }
        let j = k; while (j < line.length && !/\s/.test(line[j])) j++;
        out.push({ v: line.slice(k, j), q: false }); k = j;
      }
    }
    return out;
  }
  function parse(text) {
    const T = tokenize(text), blocks = [];
    let b = null, i = 0;
    const isKey = t => !t.q && (t.v[0] === '_' || /^(loop_|data_|global_|save_|stop_)/i.test(t.v));
    while (i < T.length) {
      const t = T[i];
      if (!t.q && /^data_/i.test(t.v)) { b = { name: t.v.slice(5), tags: {}, loops: [] }; blocks.push(b); i++; continue; }
      if (!b) { b = { name: '', tags: {}, loops: [] }; blocks.push(b); }
      if (!t.q && /^loop_$/i.test(t.v)) {
        i++; const cols = [];
        while (i < T.length && !T[i].q && T[i].v[0] === '_') cols.push(T[i++].v.toLowerCase());
        const rows = []; let row = [];
        while (i < T.length && !isKey(T[i])) { row.push(T[i++].v); if (row.length === cols.length) { rows.push(row); row = []; } }
        b.loops.push({ cols, rows }); continue;
      }
      if (!t.q && t.v[0] === '_') { b.tags[t.v.toLowerCase()] = T[i + 1] ? T[i + 1].v : ''; i += 2; continue; }
      i++;
    }
    return blocks;
  }
  const num = v => { if (v == null || v === '?' || v === '.') return null; const x = parseFloat(String(v).replace(/\(.*\)$/, '')); return isNaN(x) ? null : x; };
  function loopWith(b, tag) { return b.loops.find(l => l.cols.includes(tag)); }
  function col(l, ...names) { for (const n of names) { const k = l.cols.indexOf(n); if (k >= 0) return k; } return -1; }

  // ---------- symmetry operators ----------
  function parseOp(s) {
    const parts = s.toLowerCase().replace(/\s+/g, '').split(',');
    if (parts.length !== 3) throw new Error('対称操作を解釈できません: ' + s);
    return parts.map(p => {
      const row = [0, 0, 0]; let t = 0;
      for (const term of p.match(/[+-]?[^+-]+/g) || []) {
        const m = term.match(/^([+-]?)(\d*\.?\d*(?:\/\d+)?)?\*?([xyz])?$/);
        if (!m) throw new Error('対称操作を解釈できません: ' + s);
        const sign = m[1] === '-' ? -1 : 1;
        let c = 1;
        if (m[2]) { const [n, d] = m[2].split('/'); c = d ? +n / +d : +n; }
        if (m[3]) row['xyz'.indexOf(m[3])] += sign * c; else t += sign * c;
      }
      return { row, t };
    });
  }
  const applyOp = (op, f) => op.map(({ row, t }) => row[0] * f[0] + row[1] * f[1] + row[2] * f[2] + t);

  // ---------- cell ----------
  function cellMatrix(a, b, c, al, be, ga) {
    const r = Math.PI / 180, ca = Math.cos(al * r), cb = Math.cos(be * r), cg = Math.cos(ga * r), sg = Math.sin(ga * r);
    const cy = (ca - cb * cg) / sg, cz = Math.sqrt(Math.max(0, 1 - cb * cb - cy * cy));
    // columns: a, b, c vectors
    return [[a, b * cg, c * cb], [0, b * sg, c * cy], [0, 0, c * cz]];
  }
  const f2c = (M, f) => V.mv(M, f);

  function elementOf(type, label) {
    let s = (type && type !== '?' && type !== '.') ? type : label;
    s = String(s).replace(/[^A-Za-z].*$/, '');           // "Zn2+" -> "Zn", "C12A" -> "C"
    if (!s) s = String(label).match(/^[A-Za-z]+/)?.[0] || 'X';
    const two = s.slice(0, 2), one = s.slice(0, 1);
    if (s.length >= 2 && two[1] === two[1].toLowerCase() && C.el(two).sym !== 'X') return C.el(two).sym;
    return C.el(one).sym !== 'X' ? C.el(one).sym : 'X';
  }

  // ---------- read the asymmetric unit ----------
  function read(text) {
    const blocks = parse(text).filter(b => loopWith(b, '_atom_site_fract_x'));
    if (!blocks.length) throw new Error('_atom_site_fract_x を含むデータブロックが見つかりません');
    return blocks.map(b => {
      const g = k => num(b.tags[k]);
      const cell = [g('_cell_length_a'), g('_cell_length_b'), g('_cell_length_c'), g('_cell_angle_alpha') ?? 90, g('_cell_angle_beta') ?? 90, g('_cell_angle_gamma') ?? 90];
      if (cell.slice(0, 3).some(x => !x)) throw new Error('格子定数 (_cell_length_a/b/c) がありません');
      const sl = loopWith(b, '_space_group_symop_operation_xyz') || loopWith(b, '_symmetry_equiv_pos_as_xyz');
      let ops = [];
      if (sl) { const k = col(sl, '_space_group_symop_operation_xyz', '_symmetry_equiv_pos_as_xyz'); ops = sl.rows.map(r => parseOp(r[k])); }
      const noOps = !ops.length;
      if (noOps) ops = [parseOp('x,y,z')];
      const al = loopWith(b, '_atom_site_fract_x');
      const iL = col(al, '_atom_site_label'), iT = col(al, '_atom_site_type_symbol'), iX = col(al, '_atom_site_fract_x'), iY = col(al, '_atom_site_fract_y'), iZ = col(al, '_atom_site_fract_z');
      const iO = col(al, '_atom_site_occupancy'), iP = col(al, '_atom_site_disorder_group'), iA = col(al, '_atom_site_disorder_assembly'), iF = col(al, '_atom_site_calc_flag');
      const atoms = [];
      al.rows.forEach(r => {
        if (iF >= 0 && /^dum$/i.test(r[iF])) return;
        const f = [num(r[iX]), num(r[iY]), num(r[iZ])]; if (f.some(x => x === null)) return;
        const label = iL >= 0 ? r[iL] : '';
        const part = iP >= 0 ? (num(r[iP]) ?? 0) : 0;
        atoms.push({ label, el: elementOf(iT >= 0 ? r[iT] : null, label), f, occ: iO >= 0 ? (num(r[iO]) ?? 1) : 1, part, asm: iA >= 0 && r[iA] !== '.' && r[iA] !== '?' ? r[iA] : '' });
      });
      return { name: b.name, cell, ops, noOps, atoms, formula: b.tags['_chemical_formula_sum'] || '', sg: b.tags['_space_group_name_h-m_alt'] || b.tags['_symmetry_space_group_name_h-m'] || '' };
    });
  }

  // ---------- disorder summary ----------
  // groups: per assembly, the PART numbers present with atom counts and mean occupancy
  function disorder(d) {
    const asm = new Map();
    d.atoms.forEach(a => {
      if (!a.part) return;
      const key = a.asm || '*';
      if (!asm.has(key)) asm.set(key, new Map());
      const g = asm.get(key); const p = g.get(a.part) || { part: a.part, n: 0, occ: 0 };
      p.n++; p.occ += a.occ; g.set(a.part, p);
    });
    const out = [];
    asm.forEach((g, key) => { const parts = [...g.values()].map(p => ({ ...p, occ: p.occ / p.n })).sort((x, y) => x.part - y.part); out.push({ asm: key, parts }); });
    return out;
  }
  // choice: 'major' | 'minor' | 'all' | <PART number>
  function select(d, choice) {
    if (choice === 'all') return d.atoms.slice();
    const keep = new Map(); // asm -> part to keep (positive parts); negative parts are always kept and de-duplicated later
    disorder(d).forEach(({ asm, parts }) => {
      const pos = parts.filter(p => p.part > 0); if (!pos.length) return;
      let pick;
      if (choice === 'major') pick = pos.reduce((a, b) => b.occ > a.occ + 1e-6 ? b : a);
      else if (choice === 'minor') pick = pos.reduce((a, b) => b.occ < a.occ - 1e-6 ? b : a);
      else pick = pos.find(p => p.part === +choice) || null;
      keep.set(asm, pick ? pick.part : null);
    });
    return d.atoms.filter(a => a.part <= 0 || keep.get(a.asm || '*') === a.part);
  }

  // ---------- build molecules ----------
  // opts: { choice, largestOnly, maxAtoms }
  function build(d, opts = {}) {
    const { choice = 'major', largestOnly = false, maxAtoms = 3000 } = opts;
    const M = cellMatrix(...d.cell);
    const asym = select(d, choice);
    if (!asym.length) throw new Error('選んだ条件に合う原子がありません');
    // fragments of the asymmetric unit (connected pieces)
    const R = e => C.el(e).rcov;
    const bonded = (e1, c1, e2, c2) => { const dd = V.len(V.sub(c1, c2)); return dd > 0.5 && !(e1 === 'H' && e2 === 'H') && dd < (R(e1) + R(e2)) * 1.15; };
    const ac = asym.map(a => f2c(M, a.f));
    const frags = [], seenA = new Set();
    asym.forEach((a, i) => {
      if (seenA.has(i)) return;
      const st = [i], fr = []; seenA.add(i);
      while (st.length) { const x = st.pop(); fr.push(x); asym.forEach((b2, j) => { if (!seenA.has(j) && bonded(asym[x].el, ac[x], b2.el, ac[j])) { seenA.add(j); st.push(j); } }); }
      frags.push(fr);
    });
    // grow: add whole symmetry images (op + lattice translation) of fragments that bond to what is already there.
    // An image that lands *almost* on existing atoms (0.05-0.8 A) is a disorder partner (e.g. negative PART on a special position) and is skipped as a whole;
    // atoms that land exactly on existing ones (special positions) are merged.
    const placed = asym.map((a, i) => ({ el: a.el, c: ac[i] }));
    const near = (c) => { let best = Infinity; for (const p of placed) { const dd = V.len(V.sub(p.c, c)); if (dd < best) best = dd; } return best; };
    let capped = false, grew = true, guard = 0;
    const imgKey = new Set(['0|0,0,0'.repeat(1)]);
    while (grew && guard++ < 50) {
      grew = false;
      for (const fr of frags) for (let oi = 0; oi < d.ops.length; oi++) {
        const fimg = fr.map(i => applyOp(d.ops[oi], asym[i].f));
        const cen = fimg.reduce((s_, f) => V.add(s_, f), [0, 0, 0]).map(x => x / fimg.length);
        for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) for (let k = -2; k <= 2; k++) {
          const t = [i - Math.floor(cen[0]), j - Math.floor(cen[1]), k - Math.floor(cen[2])];
          const cs = fimg.map(f => f2c(M, [f[0] + t[0], f[1] + t[1], f[2] + t[2]]));
          // quick reject: image must come close to something already placed
          if (!cs.some(c => near(c) < 2.6)) continue;
          const dist = cs.map(near);
          if (dist.every(x => x < 0.05)) continue;                       // already there
          if (dist.some(x => x >= 0.05 && x < 0.8)) continue;            // disorder partner / clash
          if (!cs.some((c, q) => placed.some(p => bonded(asym[fr[q]].el, c, p.el, p.c)))) continue;
          cs.forEach((c, q) => { if (dist[q] >= 0.05) placed.push({ el: asym[fr[q]].el, c }); });
          grew = true;
          if (placed.length > maxAtoms) { capped = true; break; }
        }
        if (capped) break;
      }
      if (capped) break;
    }
    const atoms = placed.map(p => ({ el: p.el, p: p.c }));
    let m = C.perceiveBonds({ atoms, bonds: [] }); C.assignBondOrders(m);
    // components
    const comps = []; const seen = new Set();
    m.atoms.forEach((a, i) => { if (seen.has(i)) return; const c = C.component(m, i); c.forEach(x => seen.add(x)); comps.push(c); });
    comps.sort((a, b) => b.length - a.length);
    const info = comps.map(c => C.formula({ atoms: c.map(i => m.atoms[i]) }));
    if (largestOnly && comps.length > 1) { const drop = comps.slice(1).flat(); C.deleteAtoms(m, drop); }
    return { mol: m, components: info, capped, asymCount: asym.length };
  }

  return { parse, read, disorder, select, build, parseOp, cellMatrix };
})();
if (typeof module !== 'undefined') module.exports = CIF;
