{
const C = Core, V = C.vec;
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

// ---------- orient fragment library so planar rings lie in the screen plane ----------
function orientFrag(F) {
  const n = F.atoms.length, c = F.atoms.reduce((s, a) => V.add(s, a.p), [0, 0, 0]).map(x => x / n);
  const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  F.atoms.forEach(a => { const d = V.sub(a.p, c); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) S[i][j] += d[i] * d[j]; });
  const { vecs } = C.jacobi(S);
  let ex = vecs[2], ey = vecs[1], ez = V.cross(ex, ey);
  F.atoms.forEach(a => { const d = V.sub(a.p, c); a.p = [V.dot(d, ex), V.dot(d, ey), V.dot(d, ez)]; });
  return F;
}
C.FRAGS.forEach(orientFrag);
const getFrag = k => k === 'clip' ? S.clipFrag : C.fragByKey(k);

// ---------- state ----------
const S = {
  mol: C.empty(), meta: C.defaultMeta(), mode: 'elem', sel: [], elem: 'C', geom: 'tet', frag: 'benzene',
  style: 'bs', showNum: false, showSym: false, ends: ['fixed', 'group'], tol: 0.1, undo: [], redo: [], fmt: 'gjf', light: false, autoH: true, clip: null, clipFrag: null, pasteN: 0, boxMode: false,
};
const MODES = [
  { k: 'view', label: '選択', need: 0, icon: '<path d="M5 3l14 8-6 1.5L10 19z"/>', hint: 'クリックで選択・結合をダブルクリックでその片側（置換基）を選択・原子をダブルクリックで分子全体・Ctrl+ドラッグで範囲選択。選択した原子はドラッグで移動、Shift+ドラッグで回転' },
  { k: 'elem', label: '元素', need: 0, icon: '<circle cx="12" cy="12" r="4.5"/><path d="M12 7.5V3M16 14.5l3.5 2.5M8 14.5L4.5 17"/>', hint: '空いた場所をクリックで配置・H をクリックでその位置に結合・重原子をクリックで元素を置換（H は配位形に合わせて付け直し）' },
  { k: 'frag', label: 'フラグメント', need: 0, icon: '<path d="M12 3l7.8 4.5v9L12 21l-7.8-4.5v-9z"/><path d="M12 7l4.3 2.5v5L12 17l-4.3-2.5v-5z"/>', hint: '空いた場所をクリックで配置・H をクリックで置換基として結合' },
  { k: 'bond', label: '結合', need: 2, icon: '<circle cx="6" cy="12" r="3"/><circle cx="18" cy="12" r="3"/><path d="M9 12h6"/>', hint: '原子を2つクリック → 右のパネルで距離・結合次数を変更' },
  { k: 'angle', label: '角度', need: 3, icon: '<circle cx="5" cy="18" r="2.2"/><circle cx="12" cy="7" r="2.2"/><circle cx="19" cy="18" r="2.2"/><path d="M6.3 16.2l4.4-7.4M13.3 8.8l4.4 7.4"/>', hint: '原子を3つクリック（2番目が頂点）→ 角度を変更' },
  { k: 'dihed', label: '二面角', need: 4, icon: '<circle cx="4" cy="17" r="2"/><circle cx="9" cy="8" r="2"/><circle cx="15" cy="16" r="2"/><circle cx="20" cy="7" r="2"/><path d="M5.2 15.3L8 9.8M10.6 9.3l3 5.3M16.3 14.4l2.6-5.5"/>', hint: '原子を4つクリック（2–3番目が回転軸）→ 二面角を変更' },
  { k: 'del', label: '削除', need: 0, icon: '<path d="M4 7h16M9 7V4h6v3M6 7l1 13h10l1-13M10 11v6M14 11v6"/>', hint: '原子または結合をクリックで削除' },
];
const modeOf = k => MODES.find(m => m.k === k);

// ---------- three.js stage ----------
const vp = $('vp');
const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true, alpha: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
vp.prepend(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(30, 1, 0.1, 2000);
camera.position.set(0, 0, 20);
scene.add(camera);
scene.add(new THREE.HemisphereLight(0xffffff, 0x404858, 1.6));
const dl = new THREE.DirectionalLight(0xffffff, 2.2); dl.position.set(3, 4, 6); camera.add(dl);
const rotG = new THREE.Group(), molG = new THREE.Group();
rotG.add(molG); scene.add(rotG);
const MANY_BQ = 48, bqGeo = new THREE.IcosahedronGeometry(1, 1);
const sphGeo = new THREE.SphereGeometry(1, 36, 24), cylGeo = new THREE.CylinderGeometry(1, 1, 1, 18, 1, true);
const mats = new Map();
const matFor = col => { if (!mats.has(col)) mats.set(col, new THREE.MeshPhongMaterial({ color: col, shininess: 70, specular: 0x333333 })); return mats.get(col); };
const ghostMat = new THREE.MeshPhongMaterial({ color: 0xff4fa3, transparent: true, opacity: 0.75, shininess: 90, emissive: 0x401028 });
const frzMat = new THREE.MeshBasicMaterial({ color: 0x38d0ff, wireframe: true, transparent: true, opacity: 0.55 });
const frzGeo = new THREE.IcosahedronGeometry(1, 1);
const selMat = new THREE.MeshBasicMaterial({ color: 0x4d7cff, transparent: true, opacity: 0.3, depthWrite: false });
const hovMat = new THREE.MeshBasicMaterial({ color: 0xffd24d, transparent: true, opacity: 0.35, depthWrite: false });
const hover = new THREE.Mesh(sphGeo, hovMat); hover.visible = false; hover.renderOrder = 2; molG.add(hover);
let needs = true;
function setBg() {
  renderer.setClearColor(S.light ? 0xffffff : 0x0b0d12);
  vp.classList.toggle('light', S.light); needs = true;
}
setBg();
new ResizeObserver(() => {
  const w = vp.clientWidth, h = vp.clientHeight; if (!w || !h) return;
  renderer.setSize(w, h, false); camera.aspect = w / h; camera.updateProjectionMatrix(); needs = true;
}).observe(vp);

function atomRadius(e) {
  if (C.GHOST(e)) return S.style === 'sf' ? 0.3 : 0.17;
  const r = C.el(e).rcov;
  if (S.style === 'sf') return 0.9 + r;
  if (S.style === 'st') return 0.16;
  return Math.min(0.62, 0.2 + r * 0.33);
}
const BR = () => S.style === 'st' ? 0.16 : 0.1;

let atomMeshes = [], bondMeshes = [];
function addCyl(a, b, r, mat, data) {
  const d = V.sub(b, a), L = V.len(d); if (L < 1e-6) return;
  const m = new THREE.Mesh(cylGeo, mat);
  m.position.set((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2);
  m.scale.set(r, L, r);
  m.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), new THREE.Vector3(d[0] / L, d[1] / L, d[2] / L));
  m.userData = data; molG.add(m); bondMeshes.push(m);
}
function bondOffsetDir(b) {
  const P = S.mol.atoms, pa = P[b.a].p, pb = P[b.b].p, u = V.norm(V.sub(pb, pa));
  const k = C.nbrs(S.mol, b.a).find(x => x !== b.b), k2 = C.nbrs(S.mol, b.b).find(x => x !== b.a);
  let ref = k !== undefined ? V.sub(P[k].p, pa) : k2 !== undefined ? V.sub(P[k2].p, pb) : null;
  let v = ref ? V.sub(ref, V.mul(u, V.dot(ref, u))) : null;
  return v && V.len(v) > 1e-3 ? V.norm(v) : V.anyPerp(u);
}
function build() {
  for (const m of [...atomMeshes, ...bondMeshes]) molG.remove(m);
  for (const m of molG.children.filter(c => c.userData.overlay)) molG.remove(m);
  atomMeshes = []; bondMeshes = [];
  const P = S.mol.atoms;
  const gIdx = P.map((a, i) => C.GHOST(a.el) ? i : -1).filter(i => i >= 0), many = gIdx.length > MANY_BQ;
  P.forEach((a, i) => {
    if (many && C.GHOST(a.el)) return;
    const m = new THREE.Mesh(sphGeo, C.GHOST(a.el) ? ghostMat : matFor(C.el(a.el).color));
    m.position.set(...a.p); m.scale.setScalar(atomRadius(a.el)); m.userData = { atom: i };
    molG.add(m); atomMeshes.push(m);
  });
  if (many) { // NICS grids: one instanced mesh, smaller points
    const im = new THREE.InstancedMesh(bqGeo, ghostMat, gIdx.length), M = new THREE.Matrix4(), r = gIdx.length > 400 ? 0.09 : 0.13;
    gIdx.forEach((i, k) => { M.makeScale(r, r, r); M.setPosition(...P[i].p); im.setMatrixAt(k, M); });
    im.userData = { inst: gIdx }; molG.add(im); atomMeshes.push(im);
  }
  if (S.style !== 'sf') S.mol.bonds.forEach((b, bi) => {
    const pa = P[b.a].p, pb = P[b.b].p, mid = V.mul(V.add(pa, pb), 0.5);
    const ma = matFor(C.el(P[b.a].el).color), mb = matFor(C.el(P[b.b].el).color);
    const data = { bond: bi }, r = BR();
    const pair = (off, rr) => { addCyl(V.add(pa, off), V.add(mid, off), rr, ma, data); addCyl(V.add(mid, off), V.add(pb, off), rr, mb, data); };
    if (S.style === 'st' || b.o === 1 || b.o <= 0) { pair([0, 0, 0], r); return; }
    const v = bondOffsetDir(b);
    if (b.o >= 3) { pair([0, 0, 0], r * 0.55); pair(V.mul(v, 0.13), r * 0.5); pair(V.mul(v, -0.13), r * 0.5); }
    else if (b.o >= 2) { pair(V.mul(v, 0.085), r * 0.65); pair(V.mul(v, -0.085), r * 0.65); }
    else { pair([0, 0, 0], r * 0.85); pair(V.mul(v, 0.15), r * 0.38); }
  });
  // frozen atoms: cyan cage
  P.forEach((a, i) => { if (!a.fz) return; const m = new THREE.Mesh(frzGeo, frzMat); m.position.set(...a.p); m.scale.setScalar(atomRadius(a.el) * 1.3 + 0.05); m.userData = { overlay: true }; molG.add(m); });
  // selection overlays + measurement lines
  S.sel = S.sel.filter(i => i < P.length);
  S.sel.forEach(i => {
    const m = new THREE.Mesh(sphGeo, selMat); m.position.set(...P[i].p); m.scale.setScalar(atomRadius(P[i].el) * 1.35 + 0.06);
    m.userData = { overlay: true }; m.renderOrder = 3; molG.add(m);
  });
  if (S.sel.length > 1 && S.sel.length <= 4) {
    const g = new THREE.BufferGeometry().setFromPoints(S.sel.map(i => new THREE.Vector3(...P[i].p)));
    const l = new THREE.Line(g, new THREE.LineDashedMaterial({ color: 0x7fa2ff, dashSize: 0.12, gapSize: 0.08, depthTest: false, transparent: true }));
    l.computeLineDistances(); l.userData = { overlay: true }; l.renderOrder = 4; molG.add(l);
  }
  hover.visible = false;
  needs = true;
  updateInfo(); updateEditor(); scheduleSym(); updateUndoBtns(); updateTools();
  mvGuideObjs = []; if (S.tab === 'xf') mvRefresh();
}

// ---------- labels ----------
const labelsEl = $('labels'); let labelPool = [];
function drawLabels() {
  const P = S.mol.atoms, want = [];
  if (S.showNum || S.showSym) { const skipBq = P.filter(a => C.GHOST(a.el)).length > MANY_BQ; P.forEach((a, i) => { if (!(skipBq && C.GHOST(a.el))) want.push({ i, t: (S.showSym ? a.el : '') + (S.showNum ? (i + 1) : ''), c: '' }); }); }
  if (S.sel.length <= 4) S.sel.forEach((i, k) => want.push({ i, t: (k + 1) + ': ' + P[i].el + (i + 1), c: 's' }));
  while (labelPool.length < want.length) { const d = document.createElement('div'); labelsEl.appendChild(d); labelPool.push(d); }
  const w = vp.clientWidth, h = vp.clientHeight, v = new THREE.Vector3();
  labelPool.forEach((d, k) => {
    const q = want[k];
    if (!q) { d.style.display = 'none'; return; }
    v.set(...P[q.i].p); molG.localToWorld(v); v.project(camera);
    d.style.display = v.z < 1 ? '' : 'none';
    d.className = q.c; d.textContent = q.t;
    d.style.left = ((v.x + 1) / 2 * w) + 'px'; d.style.top = ((1 - v.y) / 2 * h) + 'px';
  });
}
function drawGizmo() {
  const q = rotG.quaternion, out = [];
  [['X', [1, 0, 0], '#ff5a5a'], ['Y', [0, 1, 0], '#3ccf6e'], ['Z', [0, 0, 1], '#5b8cff']].map(([t, v, c]) => {
    const w = new THREE.Vector3(...v).applyQuaternion(q); return { t, c, x: w.x * 26, y: -w.y * 26, z: w.z };
  }).sort((a, b) => a.z - b.z).forEach(a => out.push(`<line x1="0" y1="0" x2="${a.x.toFixed(1)}" y2="${a.y.toFixed(1)}" stroke="${a.c}" opacity="${a.z < -0.2 ? 0.45 : 1}"/><text x="${(a.x * 1.28).toFixed(1)}" y="${(a.y * 1.28).toFixed(1)}" fill="${a.c}">${a.t}</text>`));
  $('gizmo').innerHTML = out.join('');
}
(function loop() { if (needs) { renderer.render(scene, camera); drawLabels(); drawGizmo(); needs = false; } requestAnimationFrame(loop); })();

// ---------- view control ----------
// after a reorientation: look along the axis in which the molecule is thinnest, keeping Z (or Y) up
function viewThinAxis() {
  const P = S.mol.atoms; if (!P.length) return;
  const ext = [0, 1, 2].map(k => Math.max(...P.map(a => a.p[k])) - Math.min(...P.map(a => a.p[k])));
  const k = ext.indexOf(Math.min(...ext));
  const M = new THREE.Matrix4();
  if (k === 0) M.set(0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 1);       // look down X: Y right, Z up
  else if (k === 1) M.set(1, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1); // look down Y: X right, Z up
  rotG.quaternion.setFromRotationMatrix(M); needs = true;
}
function fitView(resetRot) {
  const P = S.mol.atoms;
  const c = P.length ? P.reduce((s, a) => V.add(s, a.p), [0, 0, 0]).map(x => x / P.length) : [0, 0, 0];
  const R = P.length ? Math.max(...P.map(a => V.len(V.sub(a.p, c)))) + 1.6 : 6;
  molG.position.set(-c[0], -c[1], -c[2]); rotG.position.set(0, 0, 0);
  if (resetRot) rotG.quaternion.identity();
  const fov = camera.fov * Math.PI / 360, asp = Math.min(1, camera.aspect || 1);
  camera.position.z = Math.max(6, R / Math.tan(fov) / asp * 1.05);
  needs = true;
}
const ptrs = new Map(); let drag = null, pinch = null;
vp.addEventListener('contextmenu', e => e.preventDefault());
// the floating view bar sits inside the stage: keep its clicks from reaching the 3D handlers (e.g. placing an atom in element mode)
['pointerdown', 'pointerup', 'pointermove', 'wheel', 'dblclick'].forEach(t => $('vbar').addEventListener(t, e => e.stopPropagation()));
vp.addEventListener('pointerdown', e => {
  vp.setPointerCapture(e.pointerId); ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (ptrs.size === 2) { const [a, b] = [...ptrs.values()]; pinch = { d: Math.hypot(a.x - b.x, a.y - b.y), mx: (a.x + b.x) / 2, my: (a.y + b.y) / 2, z: camera.position.z }; drag = null; return; }
  drag = { x0: e.clientX, y0: e.clientY, x: e.clientX, y: e.clientY, moved: false, pan: e.button === 2 || e.button === 1 || e.shiftKey, spin: e.altKey || (S.mode !== 'view' && (e.ctrlKey || e.metaKey)) };
  if (S.mode === 'view' && e.button === 0) {
    if (e.ctrlKey || e.metaKey || S.boxMode) { drag.box = true; drag.add = e.shiftKey || e.ctrlKey || e.metaKey || S.boxMode; drag.pan = false; }
    else if (S.sel.length) {
      const h = pickAtom(e, 10);
      if (h.atom >= 0 && S.sel.includes(h.atom)) { drag.moveSel = true; drag.rot = e.shiftKey; drag.pan = false; }
    }
  }
});
const rubber = document.createElement('div'); rubber.id = 'rubber'; vp.appendChild(rubber);
function selCentroid() { const P = S.mol.atoms; return S.sel.reduce((a, i) => V.add(a, P[i].p), [0, 0, 0]).map(x => x / S.sel.length); }
function moveSelection(dx, dy, rot) {
  const R = viewRot(), P = S.mol.atoms;
  if (rot) {
    const ang = Math.hypot(dx, dy) * 0.01; if (!ang) return;
    const ax = V.norm(V.mv(R, [dy, dx, 0])), c = selCentroid();
    S.sel.forEach(i => { P[i].p = V.rotAxis(P[i].p, c, ax, ang); });
  } else {
    const k = 2 * camera.position.z * Math.tan(camera.fov * Math.PI / 360) / vp.clientHeight;
    const d = V.mv(R, [dx * k, -dy * k, 0]);
    S.sel.forEach(i => { P[i].p = V.add(P[i].p, d); });
  }
  build();
}
function panBy(dx, dy) { const s = 2 * camera.position.z * Math.tan(camera.fov * Math.PI / 360) / vp.clientHeight; rotG.position.x += dx * s; rotG.position.y -= dy * s; }
vp.addEventListener('pointermove', e => {
  if (ptrs.has(e.pointerId)) ptrs.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (pinch && ptrs.size === 2) {
    const [a, b] = [...ptrs.values()], d = Math.hypot(a.x - b.x, a.y - b.y), mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
    camera.position.z = Math.min(400, Math.max(2, pinch.z * pinch.d / Math.max(d, 1)));
    panBy(mx - pinch.mx, my - pinch.my); pinch.mx = mx; pinch.my = my; needs = true; return;
  }
  if (!drag) { hoverAt(e); return; }
  const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
  if (Math.hypot(e.clientX - drag.x0, e.clientY - drag.y0) > 4) drag.moved = true;
  if (!drag.moved) return;
  drag.x = e.clientX; drag.y = e.clientY;
  if (drag.box) {
    const r = vp.getBoundingClientRect();
    Object.assign(rubber.style, { display: 'block', left: Math.min(drag.x0, e.clientX) - r.left + 'px', top: Math.min(drag.y0, e.clientY) - r.top + 'px', width: Math.abs(e.clientX - drag.x0) + 'px', height: Math.abs(e.clientY - drag.y0) + 'px' });
    return;
  }
  if (drag.moveSel) { if (!drag.undone) { pushUndo(); drag.undone = true; } moveSelection(dx, dy, drag.rot); return; }
  if (drag.pan) panBy(dx, dy);
  else if (drag.spin) rotG.quaternion.premultiply(new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(0, 0, 1), -dx * 0.01));
  else { const ang = Math.hypot(dx, dy) * 0.009; if (ang) rotG.quaternion.premultiply(new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(dy, dx, 0).normalize(), ang)); }
  needs = true;
});
const endPtr = e => {
  const wasPinch = !!pinch; ptrs.delete(e.pointerId);
  if (ptrs.size < 2) pinch = null;
  if (drag && drag.box && drag.moved) {
    rubber.style.display = 'none';
    const x0 = Math.min(drag.x0, e.clientX), x1 = Math.max(drag.x0, e.clientX), y0 = Math.min(drag.y0, e.clientY), y1 = Math.max(drag.y0, e.clientY);
    const hit = S.mol.atoms.map((a, i) => i).filter(i => { const [x, y] = screenOf(i); return x >= x0 && x <= x1 && y >= y0 && y <= y1; });
    S.sel = drag.add ? [...new Set([...S.sel, ...hit])] : hit;
    build(); renderCtx(); drag = null; return;
  }
  if (drag && drag.box) rubber.style.display = 'none';
  if (drag && !drag.moved && !wasPinch && e.type === 'pointerup') click(e);
  if (!ptrs.size) drag = null;
  // the view turned: screen axes in the move/rotate panel changed
  if (S.tab === 'xf' && [$('mvDir').value, $('mvAxis').value].some(v => /^s[xyz]$/.test(v))) mvRefresh();
};
function screenOf(i) { const v = new THREE.Vector3(...S.mol.atoms[i].p); molG.localToWorld(v); v.project(camera); const r = renderer.domElement.getBoundingClientRect(); return [r.left + (v.x + 1) / 2 * r.width, r.top + (1 - v.y) / 2 * r.height]; }
vp.addEventListener('pointerup', endPtr); vp.addEventListener('pointercancel', endPtr);
vp.addEventListener('pointerleave', () => { if (!drag && hover.visible) { hover.visible = false; needs = true; } });
vp.addEventListener('wheel', e => { e.preventDefault(); camera.position.z = Math.min(400, Math.max(2, camera.position.z * (1 + Math.sign(e.deltaY) * Math.min(Math.abs(e.deltaY), 100) * 0.0012))); needs = true; }, { passive: false });

const ray = new THREE.Raycaster();
function pick(e) {
  const r = renderer.domElement.getBoundingClientRect();
  ray.setFromCamera(new THREE.Vector2((e.clientX - r.left) / r.width * 2 - 1, -(e.clientY - r.top) / r.height * 2 + 1), camera);
  const hits = ray.intersectObjects([...atomMeshes, ...bondMeshes], false);
  const h = hits[0];
  if (!h) return { atom: -1, bond: -1 };
  if (h.object.userData.inst) return { atom: h.object.userData.inst[h.instanceId] ?? -1, bond: -1 };
  return { atom: h.object.userData.atom ?? -1, bond: h.object.userData.bond ?? -1 };
}
// atom under the cursor, forgiving: a bond hit gives the nearer end, a near miss gives the closest atom on screen
function pickAtom(e, tol = 14, keepBond = false) {
  const h = pick(e);
  if (h.atom >= 0) return { atom: h.atom, bond: -1, side: -1 };
  if (h.bond >= 0) {
    const b = S.mol.bonds[h.bond], A = screenOf(b.a), B = screenOf(b.b);
    const dA = Math.hypot(e.clientX - A[0], e.clientY - A[1]), dB = Math.hypot(e.clientX - B[0], e.clientY - B[1]);
    const near = dA <= dB ? b.a : b.b, far = near === b.a ? b.b : b.a;
    return keepBond ? { atom: -1, bond: h.bond, near, far } : { atom: near, bond: h.bond, near, far };
  }
  let best = -1, bd = tol;
  S.mol.atoms.forEach((a, i) => { const [x, y] = screenOf(i); const d = Math.hypot(e.clientX - x, e.clientY - y); if (d < bd) { bd = d; best = i; } });
  return { atom: best, bond: -1 };
}
function planePoint() { // point under the cursor on the plane through the rotation centre
  const pl = new THREE.Plane(new THREE.Vector3(0, 0, 1), -rotG.position.z), p = new THREE.Vector3();
  if (!ray.ray.intersectPlane(pl, p)) return [0, 0, 0];
  molG.worldToLocal(p); return [p.x, p.y, p.z];
}
function viewRot() { // screen frame -> molecule frame
  const q = new THREE.Quaternion(); molG.getWorldQuaternion(q); q.invert();
  const e = new THREE.Matrix4().makeRotationFromQuaternion(q).elements;
  return [[e[0], e[4], e[8]], [e[1], e[5], e[9]], [e[2], e[6], e[10]]];
}
let hovRaf = 0;
// bond for ring fusion under the cursor: a bond mesh that is hit, else the nearest fusable bond on screen (within 18 px)
function pickFuseBond(e) {
  const h = pick(e);
  if (h.bond >= 0) { const b = S.mol.bonds[h.bond]; if (C.fusableEdge(S.mol, b.a, b.b)) return h.bond; }
  let best = -1, bd = 18;
  S.mol.bonds.forEach((b, k) => {
    if (!C.fusableEdge(S.mol, b.a, b.b)) return;
    const A = screenOf(b.a), B = screenOf(b.b), dx = B[0] - A[0], dy = B[1] - A[1], L2 = dx * dx + dy * dy || 1;
    const s = Math.max(0, Math.min(1, ((e.clientX - A[0]) * dx + (e.clientY - A[1]) * dy) / L2));
    const d = Math.hypot(e.clientX - A[0] - s * dx, e.clientY - A[1] - s * dy);
    if (d < bd) { bd = d; best = k; }
  });
  return best;
}
function hoverAt(e) {
  if (hovRaf) return;
  hovRaf = requestAnimationFrame(() => {
    hovRaf = 0;
    if (S.mode === 'frag' && S.fuse && S.mol.atoms.length) {
      const k = pickFuseBond(e);
      if (k >= 0) { const b = S.mol.bonds[k]; hover.position.set(...V.mul(V.add(S.mol.atoms[b.a].p, S.mol.atoms[b.b].p), 0.5)); hover.scale.setScalar(0.45); hover.visible = true; }
      else hover.visible = false;
      needs = true; return;
    }
    const h = pick(e);
    if (h.atom >= 0 && S.mode !== 'view' || h.atom >= 0) {
      const a = S.mol.atoms[h.atom]; hover.position.set(...a.p); hover.scale.setScalar(atomRadius(a.el) * 1.3 + 0.05); hover.visible = true;
    } else hover.visible = false;
    needs = true;
  });
}

// ---------- undo ----------
const snap = () => JSON.stringify(S.mol);
function pushUndo() { S.undo.push(snap()); if (S.undo.length > 200) S.undo.shift(); S.redo = []; updateUndoBtns(); }
function undo() { if (!S.undo.length) return; S.redo.push(snap()); S.mol = JSON.parse(S.undo.pop()); build(); }
function redo() { if (!S.redo.length) return; S.undo.push(snap()); S.mol = JSON.parse(S.redo.pop()); build(); }
function updateUndoBtns() { $('bUndo').disabled = !S.undo.length; $('bRedo').disabled = !S.redo.length; }

// ---------- messages ----------
let msgT = 0;
function msg(t, warn) { const m = $('msg'); m.textContent = t; m.className = warn ? 'warn' : ''; clearTimeout(msgT); msgT = setTimeout(() => { m.textContent = ''; }, 6000); }

// ---------- clicks ----------
// atoms added from index n0 on that stick out of the view (e.g. a Zn phthalocyanine placed near the edge): show the whole molecule
function fitIfOut(n0) {
  const r = vp.getBoundingClientRect();
  for (let i = n0; i < S.mol.atoms.length; i++) { const [x, y] = screenOf(i); if (x < r.left || x > r.right || y < r.top || y > r.bottom) { fitView(false); return; } }
}
// ring fusion on the clicked bond i–j of the molecule
function fuseAt(i, j) {
  const F = getFrag(S.frag), ed = edgeOf(F);
  if (!ed) { msg(TR('この断片には、両端に H のある辺がないため縮環できません。'), true); return; }
  if (!C.fusableEdge(S.mol, i, j)) { msg(TR('縮環するには、両端の原子に H のある結合をクリックしてください'), true); return; }
  const before = snap();
  pushUndo();
  const r = C.fuseFragment(S.mol, i, j, F, ed[0], ed[1]);
  S.lastFuse = { before, i, j, F, ed, order: r.order, k: 0 };
  afterFuse(r);
}
function afterFuse(r) {
  const L = S.lastFuse, n0 = Math.min(...r.newAtoms);
  S.sel = []; build(); fitIfOut(n0); L.after = snap(); renderCtx();
  const ways = L.order.length > 1 ? TR`（${L.order.length} 通りの向きのうち ${L.k + 1} 番目。「向きを変える」で切り替え）` : '';
  msg(r.minDist < 1.2 ? TR`縮環しましたが、新しい環が既存の原子に近すぎます（${r.minDist.toFixed(2)} Å）。別の結合を選ぶか Clean を使ってください` + ways
    : TR`縮環しました: ${C.formula(S.mol)}` + ways, r.minDist < 1.2);
}
const fuseFlipOk = () => !!(S.lastFuse && S.lastFuse.order.length > 1 && S.lastFuse.after === snap());
function fuseFlip() {
  if (!fuseFlipOk()) return;
  const L = S.lastFuse; L.k = (L.k + 1) % L.order.length;
  S.mol = JSON.parse(L.before);
  const r = C.fuseFragment(S.mol, L.i, L.j, L.F, L.ed[0], L.ed[1], L.order[L.k]);
  afterFuse(r);
}
let lastTap = null;
function click(e) {
  const P = S.mol.atoms, mode = S.mode, need = modeOf(mode).need;
  if (mode === 'frag' && S.fuse && P.length) {
    const k = pickFuseBond(e);
    if (k >= 0) { const b = S.mol.bonds[k]; fuseAt(b.a, b.b); return; }
    const h = pick(e);
    if (h.atom >= 0 || h.bond >= 0) { msg(TR('縮環するには、両端の原子に H のある結合をクリックしてください'), true); return; }
  }
  if (mode === 'elem' || mode === 'frag') {
    const h = pickAtom(e, 10);
    const F = mode === 'elem' ? C.elementFragment(S.elem, S.geom) : fragWithSite(S.frag);
    if (h.atom >= 0) {
      const a = P[h.atom];
      if (a.el === 'H') {
        if (F.leave < 0 && F.atoms.length > 1) { msg(TR('この断片には結合点 (H) がありません。空いた場所をクリックして配置してください'), true); return; }
        pushUndo(); const n0 = P.length; C.attachFragment(S.mol, h.atom, F); S.sel = []; build(); fitIfOut(n0);
        if (S.frag === 'clip' && mode === 'frag') msg(TR('付けました。続けて別の H をクリックすると同じ断片をさらに付けられます'));
        return;
      }
      if (mode === 'elem') { // replace the element; its H are reset to the chosen geometry (CH3 → Cl gives Cl, not ClH3)
        const t = C.clone(S.mol), mp = C.setElement(t, h.atom, S.elem, S.geom), k = mp[h.atom];
        const nh = C.nbrs(t, k).filter(j => t.atoms[j].el === 'H').length;
        const nh0 = C.nbrs(S.mol, h.atom).filter(j => P[j].el === 'H').length;
        if (a.el === S.elem && nh === nh0) { msg(TR`原子 ${h.atom + 1} はすでに ${S.elem}${nh ? 'H' + (nh > 1 ? nh : '') : ''} です（H の数は下の「形」で変えられます）`); return; }
        pushUndo(); S.mol = t; S.sel = S.sel.map(i => mp[i]).filter(i => i >= 0); build();
        msg(TR`原子 ${k + 1} を ${S.elem} にしました（H ${nh} 個）`); return;
      }
      msg(TR('H 原子をクリックするとその位置に結合します')); return;
    }
    pick(e); pushUndo(); const n0 = P.length; C.placeFragment(S.mol, F, planePoint(), viewRot()); build(); fitIfOut(n0); return;
  }
  if (mode === 'del') {
    const h = pick(e);
    if (h.atom >= 0) { pushUndo(); C.deleteAtoms(S.mol, [h.atom]); S.sel = []; build(); }
    else if (h.bond >= 0) { pushUndo(); S.mol.bonds.splice(h.bond, 1); build(); }
    return;
  }
  if (mode === 'view') {
    const h = pickAtom(e, 14, true), now = performance.now();
    const dbl = lastTap && now - lastTap.t < 450 && Math.hypot(e.clientX - lastTap.x, e.clientY - lastTap.y) < 16;
    if (dbl) { // double click / double tap
      S.sel = lastTap.before; lastTap = null;
      if (h.bond >= 0) {
        const part = C.branch(S.mol, h.near, h.far);
        if (part) { S.sel = [...new Set([...S.sel, ...part])]; msg(TR`結合で切った片側 ${part.length} 原子を選択しました`); }
        else { S.sel = [...new Set([...S.sel, ...C.component(S.mol, h.near)])]; msg(TR('環の中の結合なので、つながった部分全体を選択しました')); }
      } else if (h.atom >= 0) { S.sel = [...new Set([...S.sel, ...C.component(S.mol, h.atom)])]; }
      build(); renderCtx(); return;
    }
    lastTap = { t: now, x: e.clientX, y: e.clientY, before: S.sel.slice() };
    const at = h.atom >= 0 ? h.atom : h.bond >= 0 ? h.near : -1;
    if (at < 0) { if (S.sel.length) { S.sel = []; build(); renderCtx(); } return; }
    const k = S.sel.indexOf(at);
    if (k >= 0) S.sel.splice(k, 1); else S.sel.push(at);
    build(); renderCtx(); return;
  }
  const h = pickAtom(e, 14);
  if (h.atom < 0) { if (S.sel.length) { S.sel = []; build(); renderCtx(); } return; }
  if (S.sel.length >= need) S.sel = [];
  const k = S.sel.indexOf(h.atom);
  if (k >= 0) { if (k === S.sel.length - 1) S.sel.pop(); else return; }
  else S.sel.push(h.atom);
  build(); renderCtx();
}

// ---------- side panel ----------
const PT = [
  'H', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', 'He',
  'Li', 'Be', '', '', '', '', '', '', '', '', '', '', 'B', 'C', 'N', 'O', 'F', 'Ne',
  'Na', 'Mg', '', '', '', '', '', '', '', '', '', '', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar',
  'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr',
  'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe',
  'Cs', 'Ba', 'La', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn',
];
const LAN = ['Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', 'Lu'];
const QUICK = ['H', 'C', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S', 'P', 'Si', 'B', 'Zn', 'Bq'];
const GEOM_FOR = s => {
  if (s === 'H') return ['atom', 'g1'];
  if (C.GHOST(s)) return ['atom'];
  if (C.METALS.has(s)) return ['atom', 'g1', 'lin', 'trig', 'tet', 'sqp', 'tbp', 'oct'];
  return ['atom', 'g1', 'lin', 'bent2', 'bent3', 'trig', 'pyr', 'tet', 'sqp', 'tbp', 'oct'];
};
const ENDLBL = { fixed: '固定', group: 'グループ', atom: '原子のみ' };
const UNIT = { bond: 'Å', angle: '°', dihed: '°' };

function renderRail() {
  $('rail').innerHTML = MODES.map(m => `<button class="tool" data-m="${m.k}" aria-pressed="${S.mode === m.k}" title="${esc(m.hint)}"><svg viewBox="0 0 24 24">${m.icon}</svg>${m.label}</button>`).join('');
  setHint();
}
$('rail').addEventListener('click', e => {
  const b = e.target.closest('.tool'); if (!b) return;
  setMode(b.dataset.m);
});
function setMode(k) {
  const keep = (S.mode === 'view' || k === 'view') && ['bond', 'angle', 'dihed', 'view'].includes(k) && S.sel.length === modeOf(k).need;
  S.mode = k; if (!keep && k !== 'view') S.sel = [];
  setTab('edit'); renderRail(); renderCtx(); build();
}
// ---------- side-panel tabs ----------
function setTab(t) {
  S.tab = t;
  document.querySelectorAll('#tabs [data-t]').forEach(b => b.setAttribute('aria-selected', String(b.dataset.t === t)));
  document.querySelectorAll('.tabp').forEach(p => { p.hidden = p.dataset.t !== t; });
  try { localStorage.setItem('kumitate.tab', t); } catch (e) {}
  if (t === 'nics') updateNics();
  mvRefresh();
  $('side').scrollTop = 0;
}
// the tool row in the Edit tab sticks just under the tab bar
new ResizeObserver(() => $('side').style.setProperty('--tabsH', $('tabs').offsetHeight + 'px')).observe($('tabs'));
$('tabs').addEventListener('click', e => { const b = e.target.closest('[data-t]'); if (b) setTab(b.dataset.t); });
$('tabs').addEventListener('keydown', e => {
  if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return;
  const T = [...document.querySelectorAll('#tabs [data-t]')], k = T.findIndex(b => b.dataset.t === S.tab);
  const nb = T[(k + (e.key === 'ArrowRight' ? 1 : T.length - 1)) % T.length]; setTab(nb.dataset.t); nb.focus(); e.preventDefault();
});
$('fPg').onclick = () => setTab('sym');
// buttons outside the editing card that act on the selection (data-act), enabled by data-need
$('side').addEventListener('click', e => {
  const b = e.target.closest('[data-act]'); if (!b || !b.isConnected || b.closest('#ctx') || b.disabled) return; // ctx buttons are handled (and re-rendered) by the card itself
  if (S.mode !== 'view' && S.sel.length) { S.mode = 'view'; renderRail(); }
  selAction(b.dataset.act);
});
function updateTools() {
  const n = S.sel.length;
  document.querySelectorAll('.tabp:not([data-t=edit]) [data-need]').forEach(b => { b.disabled = n < +b.dataset.need; });
  if (S.tab === 'nics') updateNics();
}

// ---------- attachment site of ring fragments ----------
S.site = {};
const siteOf = F => { const h = S.site[F.key]; return h !== undefined ? h : F.leave; };
// ring fusion: S.fuse switches the fragment tool from "replace an H" to "share an edge"; S.fedge[key] = chosen edge of F
S.fuse = false; S.fedge = {}; S.lastFuse = null;
function edgeOf(F) {
  const E = C.fusableEdges(F), s = S.fedge[F.key];
  if (s && E.some(([a, b]) => (a === s[0] && b === s[1]) || (a === s[1] && b === s[0]))) return s;
  // default: a C–C edge (benzene + pyrrole → indole, + thiophene → benzo[b]thiophene)
  return E.find(([a, b]) => F.atoms[a].el === 'C' && F.atoms[b].el === 'C') || E[0] || null;
}
function fragWithSite(key) {
  const F = getFrag(key), h = siteOf(F);
  if (h === F.leave) return F;
  const b = F.bonds.find(b => b.a === h || b.b === h);
  return { ...F, leave: h, anchor: b.a === h ? b.b : b.a };
}
function projectFrag(F) { // 2D picture of the fragment; tilt non-planar ones so every H is visible
  const zr = Math.max(...F.atoms.map(a => a.p[2])) - Math.min(...F.atoms.map(a => a.p[2]));
  const th = zr > 0.6 ? 0.6 : 0, c = Math.cos(th), sn = Math.sin(th);
  return F.atoms.map(a => { const [x, y, z] = a.p; return { x, y: y * c - z * sn, z: y * sn + z * c }; });
}
function siteSVG(F) {
  const P = projectFrag(F), W = 300, H = 210, pad = 18;
  const xs = P.map(p => p.x), ys = P.map(p => p.y);
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const k = Math.min((W - 2 * pad) / Math.max(x1 - x0, 1e-3), (H - 2 * pad) / Math.max(y1 - y0, 1e-3));
  const X = p => (W / 2 + (p.x - (x0 + x1) / 2) * k).toFixed(1), Y = p => (H / 2 - (p.y - (y0 + y1) / 2) * k).toFixed(1);
  const fuse = S.fuse, sel = fuse ? -1 : siteOf(F), ed = fuse ? edgeOf(F) : null;
  const usable = fuse ? C.fusableEdges(F) : [];
  let out = '';
  for (const b of F.bonds) {
    const a = P[b.a], q = P[b.b];
    out += `<line x1="${X(a)}" y1="${Y(a)}" x2="${X(q)}" y2="${Y(q)}" class="${b.o >= 2 ? 'b2' : b.o > 1 ? 'b15' : 'b1'}"/>`;
  }
  for (const [i, j] of usable) { // clickable edges, drawn under the atoms
    const a = P[i], q = P[j], on = ed && ((ed[0] === i && ed[1] === j) || (ed[0] === j && ed[1] === i));
    out += `<g class="es${on ? ' on' : ''}" data-e="${i},${j}" role="button" tabindex="0" aria-label="${esc(F.atoms[i].el + (i + 1) + '–' + F.atoms[j].el + (j + 1))}"><line x1="${X(a)}" y1="${Y(a)}" x2="${X(q)}" y2="${Y(q)}" class="hit"/><line x1="${X(a)}" y1="${Y(a)}" x2="${X(q)}" y2="${Y(q)}" class="ln"/></g>`;
  }
  const order = F.atoms.map((a, i) => i).sort((i, j) => P[i].z - P[j].z);
  for (const i of order) {
    const a = F.atoms[i], p = P[i];
    if (a.el === 'H' && fuse) {
      out += `<circle cx="${X(p)}" cy="${Y(p)}" r="5" class="hf"/>`;
    } else if (a.el === 'H') {
      out += `<g class="hs${i === sel ? ' on' : ''}" data-h="${i}" role="button" tabindex="0" aria-label="H${i + 1}"><circle cx="${X(p)}" cy="${Y(p)}" r="15" class="hit"/><circle cx="${X(p)}" cy="${Y(p)}" r="${i === sel ? 9 : 7}"/></g>`;
    } else {
      const col = C.el(a.el).color;
      out += `<circle cx="${X(p)}" cy="${Y(p)}" r="${a.el === 'C' ? 5 : 9}" fill="${col}" class="hv"/>` + (a.el !== 'C' ? `<text x="${X(p)}" y="${Y(p)}">${esc(a.el)}</text>` : '');
    }
  }
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="結合位置の選択">${out}</svg>`;
}
function siteInfo(F) {
  if (S.fuse) {
    const ed = edgeOf(F);
    if (!ed) return TR('この断片には、両端に H のある辺がないため縮環できません。');
    return TR`選択中: ${F.atoms[ed[0]].el}–${F.atoms[ed[1]].el} の辺（青）。分子の結合（両端に H のあるもの）をクリックすると、この辺を共有して縮環します。`;
  }
  if (siteOf(F) < 0) return TR('この断片には H がないため、空いた場所への配置だけができます。');
  const h = siteOf(F), b = F.bonds.find(b => b.a === h || b.b === h), an = b.a === h ? b.b : b.a;
  return TR`選択中: ${F.atoms[an].el} 上の H（青）。図の H をタップして変更できます。`;
}

function setHint() { $('hint').textContent = S.mode === 'frag' && S.fuse ? TR('結合をクリックで縮環（辺を共有）・空いた場所をクリックで配置') : modeOf(S.mode).hint; }
function renderCtx() {
  const ctx = $('ctx'), m = S.mode;
  setHint();
  if (m === 'elem') {
    const pt = PT.map(s => s ? `<button data-el="${s}" aria-pressed="${S.elem === s}" title="${s}">${s}</button>` : '<span></span>').join('')
      + '<span class="gap"></span>' + '<span></span><span></span><span></span>' + LAN.map(s => `<button data-el="${s}" aria-pressed="${S.elem === s}">${s}</button>`).join('');
    ctx.innerHTML = `<h2>元素</h2>
      <div class="quick">${QUICK.map(s => `<button data-el="${s}" aria-pressed="${S.elem === s}">${s}</button>`).join('')}</div>
      <details ${QUICK.includes(S.elem) ? '' : 'open'}><summary>${TR`周期表から選ぶ（現在: ${esc(S.elem)}）`}</summary><div class="pt">${pt}</div></details>
      <h2 style="margin-top:12px">配位形（H で埋めて置きます）</h2>
      <div class="geoms">${GEOM_FOR(S.elem).map(g => `<button data-g="${g}" aria-pressed="${S.geom === g}">${C.GEOMS[g].label}</button>`).join('')}</div>
      <p class="muted" style="margin:10px 0 0">H をクリックすると、その H が外れて選んだ原子が結合します。例: C 四面体で H をクリック → メチル基。<br>H 以外の原子をクリックすると元素を置き換え、その原子の H をこの配位形に合わせて付け直します。例: メチル基の C を Cl（1配位）でクリック → Cl。</p>`;
    return;
  }
  if (m === 'frag') {
    const grp = g => C.FRAGS.filter(f => f.group === g).map(f => `<button data-f="${f.key}" aria-pressed="${S.frag === f.key}">${esc(f.label)}</button>`).join('');
    if (S.frag === 'clip' && !S.clipFrag) S.frag = 'benzene';
    const F = getFrag(S.frag), isRing = F.group === '環' || F.group === 'clip';
    if (!isRing && S.fuse) S.fuse = false;
    ctx.innerHTML = `${S.clipFrag ? `<h2>コピーした断片</h2><div class="frags"><button data-f="clip" aria-pressed="${S.frag === 'clip'}">${esc(S.clipFrag.label)}</button></div>` : ''}
      <h2>環</h2><div class="frags">${grp('環')}</div>
      ${isRing ? `<div class="seg two2" id="fuseSeg" style="margin-bottom:10px"><button data-fz="0" aria-pressed="${!S.fuse}">H に付ける</button><button data-fz="1" aria-pressed="${S.fuse}" title="分子の結合と断片の辺を重ね、2 原子を共有させて環をつなぎます（ベンゼン→ナフタレンなど）">辺で縮環</button></div>
      <h2>${S.fuse ? '共有する辺' : '結合する位置'}</h2><div class="site">${siteSVG(F)}</div><p class="muted" id="siteInfo" style="margin:4px 0 ${S.fuse ? 6 : 12}px">${siteInfo(F)}</p>
      ${S.fuse ? `<div class="acts" style="margin-bottom:12px"><button class="hb" id="bFuseFlip" ${fuseFlipOk() ? '' : 'disabled'} title="直前の縮環を別の向きでやり直します（非対称な環の向き、飽和環の折れ曲がり方など）">向きを変える</button></div>` : ''}` : ''}
      <h2>置換基</h2><div class="frags">${grp('置換基')}</div>
      <p class="muted" style="margin:-4px 0 10px;font-size:11.5px">メチル・OH・NH₂・SH・ハロゲンなど 1 原子のものは、元素ツールで H をクリックします。</p>
      <h2>配位子</h2><div class="frags">${grp('配位子')}</div>
      <p class="muted" style="margin:0">分子の H をクリックすると、選んだ環・置換基がその H と置き換わって結合し、ぶつからない向きに自動で回ります。配位子は金属上の H（Zn ポルフィリンの軸位など）をクリックすると、N や O で配位します。空いた場所では画面に正対して置きます。</p>`;
    return;
  }
  if (m === 'del') { ctx.innerHTML = `<h2>削除</h2><p class="muted">原子をクリックで原子を、結合をクリックで結合だけを削除します。Ctrl+Z で戻せます。</p>`; return; }
  if (m === 'view') {
    const n = S.sel.length, dis = n ? '' : 'disabled';
    const two = n === 2 && C.findBond(S.mol, S.sel[0], S.sel[1]) >= 0;
    ctx.innerHTML = `<h2>選択</h2>
      <div class="acts">
        <button class="hb" data-act="all">全選択</button><button class="hb" data-act="inv" title="選んでいない原子を選び、選んでいる原子を外す (Ctrl+I)">反転</button><button class="hb" data-act="comp" ${dis} title="選択した原子とつながっている原子をすべて選択">つながった部分</button><button class="hb" data-act="branch" ${two ? '' : 'disabled'} title="結合した 2 原子を 1→2 の順に選んで押すと、その結合で切った 2 側を選択">片側を選択</button><button class="hb" data-act="none" ${dis}>解除</button>
        <button class="hb" data-act="box" aria-pressed="${S.boxMode}" title="ドラッグで囲んだ原子を選択（タッチ操作用。マウスでは Ctrl+ドラッグ）">範囲選択</button>
      </div>
      <div class="acts">
        <button class="hb" data-act="copy" ${dis}>コピー</button><button class="hb" data-act="cut" ${dis} title="切り取り（切れた側の原子には H を補う）">切り取り</button><button class="hb" data-act="paste" ${S.clip ? '' : 'disabled'}>貼り付け</button><button class="hb" data-act="dup" ${dis} title="コピーして横に貼り付け">複製</button><button class="hb" data-act="del" ${dis}>削除</button>
      </div>
      <h2 style="margin-top:6px">選択した原子の重心に置く</h2>
      <div class="acts">
        <button class="hb" data-act="bq0" ${dis} title="重心にゴースト原子 Bq を置く（NICS(0) など）。scan や 2D グリッドは「NICS」タブ">Bq</button><button class="hb" data-act="elc" ${dis} title="元素ツールで選んでいる元素を重心に置く（4 つの N の中心に金属を入れる、など）">${TR`${esc(S.elem)} を置く`}</button>
      </div>
      <h2 style="margin-top:6px">別の H の位置に付ける</h2>
      <div class="acts">
        <button class="hb primary" data-act="attachMove" ${dis} title="選んだ部分を元の位置から外し（元の位置は H に戻す）、次にクリックする H の位置に付ける">移動して付ける</button><button class="hb" data-act="attachCopy" ${dis} title="選んだ部分のコピーを、次にクリックする H の位置に付ける">コピーして付ける</button>
      </div>
      <div id="viewInfo" class="muted"></div>`;
    updateEditor(); return;
  }
  const need = modeOf(m).need;
  const title = { bond: TR('結合（距離）'), angle: TR('角度'), dihed: TR('二面角') }[m];
  if (S.sel.length < need) {
    ctx.innerHTML = `<h2>${title}</h2><p class="muted">${TR`原子を ${need} 個クリックしてください（${S.sel.length}/${need}）。`}${m === 'angle' ? TR('2 番目の原子が頂点です。') : m === 'dihed' ? TR('2–3 番目の結合が回転軸です。') : ''}</p>`;
    return;
  }
  const rng = m === 'bond' ? 'min="0.3" max="6" step="0.001"' : m === 'angle' ? 'min="0" max="180" step="0.1"' : 'min="-180" max="180" step="0.1"';
  const endSel = (k, label) => `<span>${label}</span><div class="seg" data-end="${k}">${['fixed', 'group', 'atom'].map(x => `<button data-v="${x}" aria-pressed="${S.ends[k] === x}">${ENDLBL[x]}</button>`).join('')}</div>`;
  const a0 = S.sel[0], aN = S.sel[need - 1], P = S.mol.atoms;
  ctx.innerHTML = `<h2>${title}</h2>
    <div class="chips">${S.sel.map((i, k) => `<span class="chip">${k + 1}: ${P[i].el}${i + 1}</span>`).join('')}</div>
    <div class="big"><input id="valN" type="number" ${rng}><span>${UNIT[m]}</span>${m === 'bond' ? '<button class="hb" id="bIdeal" title="元素と結合次数から決まる標準的な結合長にする" style="height:30px;padding:0 8px;font-size:12px">標準値</button>' : ''}<span id="valOrig" class="muted"></span></div>
    <input id="valR" type="range" ${rng}>
    <div class="ends">${endSel(0, TR`${P[a0].el}${a0 + 1} 側`)}${endSel(1, TR`${P[aN].el}${aN + 1} 側`)}</div>
    ${m === 'bond' ? `<h2 style="margin-top:14px">結合次数</h2><div class="seg" id="ordSeg">${[[0, TR('なし')], [1, TR('単')], [2, TR('二重')], [3, TR('三重')], [1.5, TR('芳香族')]].map(([o, l]) => `<button data-o="${o}">${l}</button>`).join('')}</div><label class="chk" style="margin-top:8px"><input type="checkbox" id="autoH" ${S.autoH ? 'checked' : ''}>結合次数に合わせて H を自動調整</label>` : ''}
    <p class="muted" style="margin:10px 0 0">「グループ」はその原子に繋がる側をまとめて動かします。環の中の結合では末端原子だけが動きます。</p>`;
  const N = $('valN'), R = $('valR');
  R.addEventListener('pointerdown', pushUndo);
  R.addEventListener('keydown', e => { if (e.key.startsWith('Arrow') || e.key === 'PageUp' || e.key === 'PageDown') pushUndo(); });
  R.addEventListener('input', () => applyValue(+R.value, 'range'));
  N.addEventListener('change', () => { if (N.value === '' || isNaN(+N.value)) return; pushUndo(); applyValue(+N.value, 'num'); });
  N.addEventListener('keydown', e => { if (e.key === 'Enter') N.dispatchEvent(new Event('change')); });
  updateEditor();
}
function currentValue() {
  const s = S.sel, m = S.mode;
  if (m === 'bond') return C.dist(S.mol, s[0], s[1]);
  if (m === 'angle') return C.angle(S.mol, s[0], s[1], s[2]);
  return C.dihedral(S.mol, s[0], s[1], s[2], s[3]);
}
function applyValue(v, src) {
  const s = S.sel, m = S.mode, [ei, ej] = S.ends;
  if (ei === 'fixed' && ej === 'fixed') { msg(TR('両側とも「固定」になっています。どちらかを動かす設定にしてください'), true); updateEditor(); return; }
  let r;
  if (m === 'bond') r = C.setDistance(S.mol, s[0], s[1], Math.max(0.3, v), ei, ej);
  else if (m === 'angle') r = C.setAngle(S.mol, s[0], s[1], s[2], Math.min(180, Math.max(0, v)), ei, ej);
  else r = C.setDihedral(S.mol, s[0], s[1], s[2], s[3], v, ei, ej);
  if (r.ring) msg(TR('環の中の結合なので、グループではなく末端の原子だけを動かしました'), true);
  editSrc = src; build(); editSrc = null;
}
let editSrc = null;
function updateEditor() {
  const m = S.mode, need = modeOf(m).need;
  if (m === 'view') {
    const el = $('viewInfo'); if (!el) return;
    const P = S.mol.atoms, s = S.sel;
    if (!s.length) { el.innerHTML = '<b>置換基だけを選ぶには</b>、根元の結合を置換基側に寄せてダブルクリック（ダブルタップ）します。原子をダブルクリックすると分子全体を選択します。<br><br>クリックで 1 原子ずつ選択・解除、Ctrl+ドラッグで範囲選択。選択した原子をドラッグで移動、Shift+ドラッグで回転。Ctrl+C / Ctrl+X / Ctrl+V も使えます。'; return; }
    if (s.length > 4) { el.innerHTML = `<p>${TR`<b>${s.length} 原子</b>を選択中（${esc(C.formula({ atoms: s.map(i => P[i]) }))}）`}</p><p>ドラッグで移動、Shift+ドラッグで回転。「移動して付ける」を押してから H をクリックすると、その位置に付け替えます。</p>`; return; }
    let t = s.map((i, k) => `<div>${k + 1}: <b>${P[i].el}${i + 1}</b> (${P[i].p.map(x => x.toFixed(4)).join(', ')})</div>`).join('');
    if (s.length === 2) t += `<p>距離 <b>${C.dist(S.mol, s[0], s[1]).toFixed(4)} Å</b></p>`;
    if (s.length === 3) t += `<p>角度 <b>${C.angle(S.mol, s[0], s[1], s[2]).toFixed(2)}°</b></p>`;
    if (s.length === 4) t += `<p>二面角 <b>${C.dihedral(S.mol, s[0], s[1], s[2], s[3]).toFixed(2)}°</b></p>`;
    if (s.length >= 2 && s.length <= 4) t += `<p class="muted">${TR`左のツールで「${['', '', TR('結合'), TR('角度'), TR('二面角')][s.length]}」に切り替えると、この選択のまま値を編集できます。`}</p>`;
    el.innerHTML = t; return;
  }
  if (!['bond', 'angle', 'dihed'].includes(m) || S.sel.length !== need) return;
  const N = $('valN'), R = $('valR'); if (!N) return;
  const v = currentValue(), d = m === 'bond' ? 4 : 2;
  if (editSrc !== 'num') N.value = v.toFixed(d);
  if (editSrc !== 'range') R.value = v;
  const os = $('ordSeg');
  if (os) {
    const bi = C.findBond(S.mol, S.sel[0], S.sel[1]), o = bi >= 0 ? S.mol.bonds[bi].o : 0;
    os.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(+b.dataset.o === o)));
    $('valOrig').textContent = bi < 0 ? TR('（結合なし）') : '';
  }
}
function pickSite(g) { const F = getFrag(S.frag); if (g.dataset.e) S.fedge[F.key] = g.dataset.e.split(',').map(Number); else S.site[F.key] = +g.dataset.h; renderCtx(); }
$('ctx').addEventListener('keydown', e => { const g = e.target.closest && e.target.closest('[data-h],[data-e]'); if (g && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); pickSite(g); } });
$('ctx').addEventListener('click', e => {
  const g = e.target.closest('[data-h],[data-e]'); if (g) { pickSite(g); return; }
  const b = e.target.closest('button'); if (!b) return;
  if (b.dataset.act) { e.stopPropagation(); selAction(b.dataset.act); return; }
  if (b.dataset.el) { S.elem = b.dataset.el; S.geom = C.DEFAULT_GEOM[S.elem] || (C.METALS.has(S.elem) ? 'atom' : 'g1'); if (!GEOM_FOR(S.elem).includes(S.geom)) S.geom = 'atom'; renderCtx(); return; }
  if (b.dataset.g) { S.geom = b.dataset.g; renderCtx(); return; }
  if (b.dataset.f) { S.frag = b.dataset.f; renderCtx(); return; }
  if (b.dataset.fz) { S.fuse = b.dataset.fz === '1'; renderCtx(); msg(S.fuse ? TR('辺で縮環: 分子の結合をクリックしてください') : TR('H に付ける: 分子の H をクリックしてください')); return; }
  if (b.id === 'bFuseFlip') { fuseFlip(); return; }
  const seg = b.closest('[data-end]');
  if (seg) { S.ends[+seg.dataset.end] = b.dataset.v; seg.querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', String(x === b))); return; }
  if (b.id === 'bIdeal') {
    const bi = C.findBond(S.mol, S.sel[0], S.sel[1]), o = bi >= 0 ? S.mol.bonds[bi].o : 1, P = S.mol.atoms;
    pushUndo(); applyValue(C.idealBond(P[S.sel[0]].el, P[S.sel[1]].el, o), 'ideal'); return;
  }
  if (b.dataset.o !== undefined) {
    pushUndo(); C.setBondOrder(S.mol, S.sel[0], S.sel[1], +b.dataset.o);
    if ($('autoH') && $('autoH').checked && S.sel.every(i => S.mol.atoms[i].el !== 'H')) {
      const map = C.rehydrogenate(S.mol, S.sel.slice()); S.sel = S.sel.map(i => map[i]);
    }
    build(); renderCtx();
  }
});

$('ctx').addEventListener('change', e => { if (e.target.id === 'autoH') S.autoH = e.target.checked; });

// ---------- info & symmetry ----------
function updateInfo() {
  $('fFormula').textContent = S.mol.atoms.length ? C.formula(S.mol) : '—';
  const ng = S.mol.atoms.filter(a => C.GHOST(a.el)).length;
  const nf = S.mol.atoms.filter(a => a.fz).length;
  $('fCount').textContent = TR`${S.mol.atoms.length - ng} 原子・${S.mol.bonds.length} 結合${ng ? TR`・ゴースト ${ng}` : ''}${nf ? TR`・固定 ${nf}` : ''}`;
}
const pgHTML = pg => pg === '—' ? '—' : esc(pg[0]) + (pg.length > 1 ? `<sub>${esc(pg.slice(1))}</sub>` : '');
let symT = 0;
function scheduleSym() { clearTimeout(symT); symT = setTimeout(runSym, 220); }
function runSym() {
  const n = S.mol.atoms.filter(a => !C.GHOST(a.el)).length;
  if (n > 600) { $('pg').innerHTML = '—'; $('fPgV').innerHTML = '—'; $('pgInfo').textContent = TR('原子数が多いため自動判定を省略'); return; }
  const r = C.analyze(S.mol, S.tol);
  $('pg').innerHTML = pgHTML(r.pg); $('fPgV').innerHTML = pgHTML(r.pg);
  $('pgInfo').textContent = r.atomic ? TR('単原子') : r.linear ? TR('直線分子') : (r.consistent ? TR`位数 ${r.order}` : TR('（要素が不完全）'));
}
$('bStd').addEventListener('click', () => {
  if (!S.mol.atoms.length) return;
  pushUndo(); const r = C.standardOrient(S.mol, S.tol); build(); fitView(true); viewThinAxis();
  msg(TR`標準配向にしました（${r.pg}：電荷中心を原点に${/^C[1i]$/.test(r.pg) ? TR('移動のみ') : TR('、主軸を Z に')}）`);
});
$('frz').addEventListener('click', e => {
  const b = e.target.closest('[data-f]'); if (!b || !S.mol.atoms.length) return;
  pushUndo();
  if (b.dataset.f === 'heavy') { C.freezeHeavy(S.mol); const n = S.mol.atoms.filter(a => a.fz).length; msg(TR`H 以外の ${n} 原子を固定しました（H だけが最適化されます）`); }
  else { C.setFrozen(S.mol, S.mol.atoms.map((a, i) => i), false); msg(TR('固定をすべて解除しました')); }
  build();
});
$('xform').addEventListener('click', e => {
  const b = e.target.closest('[data-x]'); if (!b || !S.mol.atoms.length) return;
  const k = b.dataset.x, sel = S.mode === 'view' ? S.sel : [];
  if (k === 'axz') {
    if (sel.length !== 2) { msg(TR('選択モードで原子を 2 つ（1→2 の順に）選んでから押してください'), true); return; }
    pushUndo(); C.alignToZ(S.mol, sel[0], sel[1]); build(); msg(TR`${S.mol.atoms[sel[0]].el}${sel[0] + 1} を原点、${S.mol.atoms[sel[1]].el}${sel[1] + 1} を +Z 軸上に置きました`); return;
  }
  if (k === 'org') {
    const idx = sel.length ? sel : S.mol.atoms.map((a, i) => i);
    pushUndo(); C.transform(S.mol, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], C.centroid(S.mol, idx)); build(); fitView(false);
    msg(sel.length ? TR`選択した ${sel.length} 原子の重心を原点にしました` : TR('全原子の重心を原点にしました')); return;
  }
  pushUndo(); C.transform(S.mol, C.XFORM[k]); build();
  msg({ inv: TR('原点で反転しました（鏡像体）'), mxy: TR('XY 面で鏡映しました（鏡像体）'), myz: TR('YZ 面で鏡映しました（鏡像体）'), mxz: TR('XZ 面で鏡映しました（鏡像体）') }[k] || TR`${b.textContent} 回転しました`);
});
// ---------- move / rotate / copy (Coordinates tab) ----------
function mvTargetIdx() { return S.mode === 'view' && S.sel.length ? S.sel.slice() : S.mol.atoms.map((a, i) => i); }
function mvNum(id) { const v = parseFloat($(id).value); return Number.isFinite(v) ? v : 0; }
// atoms a and b (1-based inputs); filled from the first two selected atoms when empty
function mvAtoms() {
  const n = S.mol.atoms.length, a = Math.round(mvNum('mvA')) - 1, b = Math.round(mvNum('mvB')) - 1;
  return { a: a >= 0 && a < n ? a : -1, b: b >= 0 && b < n ? b : -1 };
}
// unit vector for a direction / axis choice; returns { u } or { err }
function mvVector(kind, idx, vecIds) {
  const P = S.mol.atoms;
  if (kind === 'x') return { u: [1, 0, 0] }; if (kind === 'y') return { u: [0, 1, 0] }; if (kind === 'z') return { u: [0, 0, 1] };
  if (kind === 'sx' || kind === 'sy' || kind === 'sz') { const R = viewRot(); return { u: V.norm(V.mv(R, kind === 'sx' ? [1, 0, 0] : kind === 'sy' ? [0, 1, 0] : [0, 0, 1])) }; }
  if (kind === 'v') { const u = vecIds.map(mvNum); return V.len(u) < 1e-9 ? { err: TR('ベクトルが 0 です') } : { u: V.norm(u) }; }
  if (kind === 'ab') {
    const { a, b } = mvAtoms();
    if (a < 0 || b < 0 || a === b) return { err: TR('原子 a と b の番号を入れてください（「番号」にチェックで表示）') };
    const d = V.sub(P[b].p, P[a].p); return V.len(d) < 1e-6 ? { err: TR('原子 a と b が重なっています') } : { u: V.norm(d) };
  }
  if (idx.length < 2) return { err: TR('対象の原子が少なすぎて軸を決められません') };
  const ax = C.principalAxes(S.mol, idx);
  if (kind === 'n' && ax.n < 3) return { err: TR('面の法線には 3 原子以上が必要です') };
  return { u: kind === 'n' ? ax.normal : kind === 'l' ? ax.long : ax.short };
}
// everything the buttons and the guide need, or { err }
function mvPlan() {
  if (!S.mol.atoms.length) return { err: TR('原子がありません') };
  const idx = mvTargetIdx(), dist = mvNum('mvDist'), ang = mvNum('mvAng');
  const out = { idx, dist, ang, vec: [0, 0, 0], axis: null, center: C.centroid(S.mol, idx) };
  if (dist) { const r = mvVector($('mvDir').value, idx, ['mvDx', 'mvDy', 'mvDz']); if (r.err) return r; out.dir = r.u; out.vec = V.mul(r.u, dist); }
  if (ang) {
    const k = $('mvAxis').value, r = mvVector(k, idx, ['mvAx', 'mvAy', 'mvAz']); if (r.err) return r; out.axis = r.u;
    const cen = k === 'ab' ? 'a' : $('mvCen').value;
    if (cen === 'o') out.center = [0, 0, 0];
    else if (cen === 'a') { const { a } = mvAtoms(); if (a < 0) return { err: TR('原子 a の番号を入れてください（「番号」にチェックで表示）') }; out.center = S.mol.atoms[a].p.slice(); }
  }
  return out;
}
function fmtV(u) { return '(' + u.map(x => (Math.abs(x) < 5e-4 ? 0 : x).toFixed(3)).join(', ') + ')'; }
function mvRefresh() {
  const used = k => $('mvDir').value === k || $('mvAxis').value === k;
  $('mvDirVec').hidden = $('mvDir').value !== 'v'; $('mvAxVec').hidden = $('mvAxis').value !== 'v';
  $('mvAB').hidden = !used('ab') && $('mvCen').value !== 'a';
  $('mvCen').disabled = $('mvAxis').value === 'ab';
  if (!$('mvAB').hidden && !$('mvA').value && S.sel.length >= 2) { $('mvA').value = S.sel[0] + 1; $('mvB').value = S.sel[1] + 1; }
  const idx = mvTargetIdx();
  $('mvTarget').textContent = !S.mol.atoms.length ? '' : S.mode === 'view' && S.sel.length ? TR`対象: 選択中の ${idx.length} 原子（${C.formula({ atoms: idx.map(i => S.mol.atoms[i]) })}）` : TR`対象: 全体 ${idx.length} 原子（${C.formula(S.mol)}）`;
  const p = S.mol.atoms.length ? mvPlan() : null;
  $('mvGuide').textContent = !p ? '' : p.err ? p.err : [p.dist ? TR`ずらす向き ${fmtV(p.dir)}` : '', p.ang ? TR`回転軸 ${fmtV(p.axis)}・中心 ${fmtV(p.center)}` : ''].filter(Boolean).join(' / ') || TR('距離と角度がどちらも 0 です');
  $('mvGuide').className = 'muted' + (p && p.err ? ' warnt' : '');
  drawMvGuide(p);
}
// orange line = rotation axis, green arrow = shift; shown only while the Coordinates tab is open
var mvGuideObjs = [];   // var: build() may run before this line
function drawMvGuide(p) {
  for (const o of mvGuideObjs) molG.remove(o); mvGuideObjs = [];
  if (S.tab !== 'xf' || !p || p.err) { needs = true; return; }
  const P = S.mol.atoms, c0 = C.centroid(S.mol, p.idx), ext = Math.max(2, ...p.idx.map(i => V.len(V.sub(P[i].p, c0)))) + 1.5;
  const add = (o) => { o.userData = { overlay: true, guide: true }; o.renderOrder = 5; molG.add(o); mvGuideObjs.push(o); };
  const line = (a, b, col) => { const g = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(...a), new THREE.Vector3(...b)]); add(new THREE.Line(g, new THREE.LineBasicMaterial({ color: col, depthTest: false, transparent: true }))); };
  if (p.axis) {
    const cc = V.add(p.center, V.mul(p.axis, V.dot(V.sub(c0, p.center), p.axis))); // point of the axis next to the target
    line(V.sub(cc, V.mul(p.axis, ext)), V.add(cc, V.mul(p.axis, ext)), 0xff9a3c);
    const cone = new THREE.Mesh(new THREE.ConeGeometry(0.16, 0.45, 16), new THREE.MeshBasicMaterial({ color: 0xff9a3c, depthTest: false, transparent: true }));
    cone.position.set(...V.add(cc, V.mul(p.axis, ext))); cone.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), new THREE.Vector3(...p.axis)); add(cone);
  }
  if (p.dist) {
    const end = V.add(c0, p.vec); line(c0, end, 0x3ccf7a);
    const cone = new THREE.Mesh(new THREE.ConeGeometry(0.14, 0.4, 16), new THREE.MeshBasicMaterial({ color: 0x3ccf7a, depthTest: false, transparent: true }));
    cone.position.set(...end); cone.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), new THREE.Vector3(...V.norm(p.vec))); add(cone);
  }
  needs = true;
}
['mvDir', 'mvAxis', 'mvCen'].forEach(id => $(id).addEventListener('change', mvRefresh));
['mvDist', 'mvAng', 'mvDx', 'mvDy', 'mvDz', 'mvAx', 'mvAy', 'mvAz', 'mvA', 'mvB'].forEach(id => $(id).addEventListener('input', mvRefresh));
$('bMove').onclick = () => {
  const p = mvPlan(); if (p.err) { msg(p.err, true); return; }
  if (!p.dist && !p.ang) { msg(TR('距離と角度がどちらも 0 です'), true); return; }
  pushUndo(); C.moveAtoms(S.mol, p.idx, p.vec, p.ang, p.axis || [0, 0, 1], p.center); build();
  msg(TR`${p.idx.length} 原子を動かしました（${[p.ang ? TR`回転 ${p.ang}°` : '', p.dist ? TR`移動 ${p.dist} Å` : ''].filter(Boolean).join(' · ')}）。Ctrl+Z で戻せます`);
};
$('bRep').onclick = () => {
  const p = mvPlan(); if (p.err) { msg(p.err, true); return; }
  const n = Math.round(mvNum('mvN'));
  if (!(n >= 1 && n <= 50)) { msg(TR('個数は 1〜50 にしてください'), true); return; }
  pushUndo();
  const added = C.replicate(S.mol, p.idx, p.vec, n, p.ang, p.axis || [0, 0, 1], p.center);
  if (S.mode !== 'view') { S.mode = 'view'; renderRail(); }
  S.sel = added; build(); renderCtx(); fitView(false);
  msg(TR`${n} 個複製しました（${p.dist} Å 間隔${p.ang ? TR`、${p.ang}° ずつ回転` : ''}）。複製した原子を選択中です`);
};
$('tol').addEventListener('change', () => { S.tol = +$('tol').value; runSym(); });
function shiftStats(P0) { // RMSD and max displacement against earlier positions (same atom order)
  let s2 = 0, mx = 0; const n = S.mol.atoms.length;
  S.mol.atoms.forEach((a, i) => { const d = V.len(V.sub(a.p, P0[i])); s2 += d * d; if (d > mx) mx = d; });
  return { rmsd: Math.sqrt(s2 / Math.max(n, 1)), max: mx };
}
const pgTxt = pg => pg;
$('bSym').addEventListener('click', () => {
  if (!S.mol.atoms.length) return;
  const snapB = snap(), P0 = S.mol.atoms.map(a => a.p.slice()), pg0 = C.analyze(S.mol, 0.01).pg;
  const r = C.symmetrize(S.mol, S.tol);
  if (r.error) { msg(r.error, true); return; }
  if (!r.changed) { msg(TR`点群 ${r.pg}: 対称化する要素がありません`); return; }
  S.undo.push(snapB); S.redo = [];
  const st = shiftStats(P0), pg1 = C.analyze(S.mol, 0.001).pg;
  const std = $('cStd').checked;
  if (std) C.standardOrient(S.mol, S.tol);
  build(); if (std) { fitView(true); viewThinAxis(); }
  msg(TR`対称化: 点群 ${pg0} → ${pg1}（RMSD ${st.rmsd.toFixed(4)} Å、最大移動 ${st.max.toFixed(4)} Å）${std ? TR('・標準配向にしました') : ''}`, st.max > 0.3);
});

// ---------- header buttons ----------
$('bUndo').onclick = undo; $('bRedo').onclick = redo;
$('bNew').onclick = () => { if (!S.mol.atoms.length) return; pushUndo(); S.mol = C.empty(); S.sel = []; S.meta = C.defaultMeta(); baseName = 'molecule'; fillMeta(); build(); fitView(true); };
// with atoms selected (Select tool) only those get H / lose their H
const selForH = () => S.mode === 'view' && S.sel.length ? S.sel.slice() : null;
$('bAddH').onclick = () => {
  const only = selForH();
  pushUndo(); const n = C.addHydrogens(S.mol, only); build();
  msg(n.length ? (only ? TR`選択した原子に H を ${n.length} 個付加しました` : TR`H を ${n.length} 個付加しました`) : TR('付加できる位置がありません'));
};
$('bDelH').onclick = () => {
  const only = selForH();
  if (!only) { pushUndo(); C.removeHydrogens(S.mol); S.sel = []; build(); return; }
  const m = S.mol, hs = new Set();
  for (const i of only) { if (m.atoms[i].el === 'H') hs.add(i); else C.nbrs(m, i).forEach(j => { if (m.atoms[j].el === 'H') hs.add(j); }); }
  if (!hs.size) { msg(TR('選択した原子に H はありません')); return; }
  pushUndo(); const mp = C.deleteAtoms(m, [...hs]); S.sel = S.sel.map(i => mp[i]).filter(i => i >= 0); build();
  msg(TR`選択した原子の H を ${hs.size} 個削除しました`);
};
let cleaning = null;
$('bClean').onclick = () => {
  if (cleaning) { cleaning.stop = true; return; }
  if (!S.mol.atoms.length) return;
  const only = S.mode === 'view' && S.sel.length ? S.sel.slice() : null;
  pushUndo();
  const P0 = S.mol.atoms.map(a => a.p.slice()), pg0 = C.analyze(S.mol, S.tol).pg;
  const run = C.cleanStart(S.mol, only);
  cleaning = { stop: false };
  $('bClean').textContent = TR('停止');
  const t0 = performance.now();
  (function frame() {
    const r = run.step(25); run.apply(); build();
    if (r.done || cleaning.stop || performance.now() - t0 > 20000) {
      const stopped = cleaning.stop && !r.done;
      cleaning = null; $('bClean').textContent = 'Clean';
      const nf = S.mol.atoms.filter(a => a.fz).length;
      const st = shiftStats(P0), pg1 = C.analyze(S.mol, S.tol).pg;
      msg(TR`${stopped ? TR('Clean を途中で停止') : 'Clean'}: RMSD ${st.rmsd.toFixed(3)} Å、最大移動 ${st.max.toFixed(3)} Å${pg0 !== pg1 ? TR`、点群 ${pg0} → ${pg1}` : TR`、点群 ${pg1} のまま`}${only ? TR`（選択した ${only.length} 原子のみ）` : ''}${nf ? TR`（固定 ${nf} 原子は不動）` : ''}`, st.max > 0.5);
      return;
    }
    requestAnimationFrame(frame);
  })();
};
// small menus under the toolbar buttons (fixed position: the toolbar scrolls horizontally)
function openPop(id, btn) {
  const pop = $(id), open = pop.hidden;
  closePops();
  if (!open) return;
  pop.hidden = false; btn.setAttribute('aria-expanded', 'true');
  const r = btn.getBoundingClientRect(), w = pop.offsetWidth;
  pop.style.left = Math.max(8, Math.min(r.right - w, innerWidth - w - 8)) + 'px'; pop.style.top = (r.bottom + 6) + 'px';
}
function closePops() { for (const [p, b] of [['hPop', 'bAddHMore'], ['pPop', 'bPercMore']]) { $(p).hidden = true; $(b).setAttribute('aria-expanded', 'false'); } }
document.addEventListener('pointerdown', e => { if (!e.target.closest('.hpop,.split')) closePops(); });
document.addEventListener('keydown', e => { if (e.key === 'Escape') closePops(); });
$('bAddHMore').onclick = e => openPop('hPop', e.currentTarget);
$('bPercMore').onclick = e => openPop('pPop', e.currentTarget);
const hOpt = { hy: '', hn: '' };
$('hPop').addEventListener('click', e => {
  const b = e.target.closest('button'); if (!b) return;
  if (b.dataset.hy !== undefined) { hOpt.hy = b.dataset.hy; $('hHyb').querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', String(x === b))); return; }
  if (b.dataset.hn !== undefined) { hOpt.hn = b.dataset.hn; $('hNum').querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', String(x === b))); return; }
  if (b.id !== 'hApply') return;
  const m = S.mol, sel = selForH();
  if (!sel) { msg(TR('選択ツールで、H を付け直す原子を選んでください'), true); return; }
  // selected H count as their parent atom
  const tg = [...new Set(sel.map(i => m.atoms[i].el === 'H' ? C.nbrs(m, i)[0] : i).filter(i => i !== undefined && m.atoms[i].el !== 'H'))];
  if (!tg.length) { msg(TR('選択ツールで、H を付け直す原子を選んでください'), true); return; }
  pushUndo();
  const r = C.setHydrogens(m, tg, hOpt.hy || null, hOpt.hn === '' ? null : +hOpt.hn);
  S.sel = tg.map(i => r.map[i]).filter(i => i >= 0); build();
  msg(TR`${tg.length} 原子の H を付け直しました（H ${r.added.length} 個、${hOpt.hy ? hOpt.hy.replace('3', '³').replace('2', '²') : TR('混成は自動')}${hOpt.hn === '' ? '' : TR`、各 ${hOpt.hn} 個`}）`);
});
function rebuildBonds(mode) {
  pushUndo(); C.perceiveBonds(S.mol);
  if (mode === 'keep') { build(); msg(TR('距離から結合を作り直しました（既存の結合次数は保持）')); return; }
  const r = C.assignBondOrders(S.mol, { mode }); build();
  const u = r.unsatisfied;
  msg(u.length ? TR`距離から結合と結合次数を作り直しました。原子価を満たせない原子が ${u.length} 個あります（${u.slice(0, 6).map(i => S.mol.atoms[i].el + (i + 1)).join(', ')}${u.length > 6 ? ' …' : ''}）: 電荷・ラジカル・H の不足の可能性` : TR('距離から結合と結合次数を作り直しました'), u.length > 0);
  if (u.length && S.mode === 'view') { S.sel = u.slice(); build(); }
}
$('bPerc').onclick = () => rebuildBonds('geom');
$('pPop').addEventListener('click', e => { const b = e.target.closest('[data-pm]'); if (!b) return; closePops(); rebuildBonds(b.dataset.pm); });
$('style').onchange = () => { S.style = $('style').value; build(); };
$('cNum').onchange = () => { S.showNum = $('cNum').checked; needs = true; };
$('cSym').onchange = () => { S.showSym = $('cSym').checked; needs = true; };
$('bBg').onclick = () => { S.light = !S.light; setBg(); };
$('bFit').onclick = () => fitView(false);
// ---------- viewpoint: look along an axis / turn by 90 degrees (only the view changes, never the coordinates) ----------
let viewAnim = 0, viewTarget = null;
function animateView(qT) {
  cancelAnimationFrame(viewAnim); viewTarget = qT;
  const q0 = rotG.quaternion.clone(), t0 = performance.now(), D = 220;
  const step = now => {
    const t = Math.min(1, (now - t0) / D), e = t < 0.5 ? 2 * t * t : 1 - (-2 * t + 2) ** 2 / 2;
    rotG.quaternion.slerpQuaternions(q0, qT, e); needs = true;
    if (t < 1) viewAnim = requestAnimationFrame(step); else viewTarget = null;
  };
  viewAnim = requestAnimationFrame(step);
}
const VIEW_AXES = { // toward the viewer (t) and screen-up (u); screen-right = u x t
  '+x': [[1, 0, 0], [0, 0, 1]], '-x': [[-1, 0, 0], [0, 0, 1]], '+y': [[0, 1, 0], [0, 0, 1]],
  '-y': [[0, -1, 0], [0, 0, 1]], '+z': [[0, 0, 1], [0, 1, 0]], '-z': [[0, 0, -1], [0, 1, 0]],
};
function lookAlong(k) {
  const [t, u] = VIEW_AXES[k], r = V.cross(u, t), M = new THREE.Matrix4();
  M.set(r[0], r[1], r[2], 0, u[0], u[1], u[2], 0, t[0], t[1], t[2], 0, 0, 0, 0, 1);
  animateView(new THREE.Quaternion().setFromRotationMatrix(M));
  const up = 'XYZ'[u.findIndex(x => x)], nm = k.replace('-', '−').toUpperCase();
  msg(TR`${nm} 側から見ています（上が ${up}）。座標は変わっていません`);
}
function turnView(d) {
  const ax = { l: [0, 1, 0, -1], r: [0, 1, 0, 1], u: [1, 0, 0, -1], d: [1, 0, 0, 1], ccw: [0, 0, 1, 1], cw: [0, 0, 1, -1] }[d];
  const qa = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(ax[0], ax[1], ax[2]), ax[3] * Math.PI / 2);
  const base = (viewTarget || rotG.quaternion).clone(); // repeated presses stack on the target, not on a half-turned view
  animateView(qa.multiply(base));
}
function toggleVpop(open) {
  const o = open ?? $('vpop').hidden; $('vpop').hidden = !o; $('bView').setAttribute('aria-expanded', String(o));
}
$('bView').onclick = () => toggleVpop();
$('vpop').addEventListener('click', e => {
  const b = e.target.closest('button'); if (!b) return;
  if (b.dataset.va) lookAlong(b.dataset.va); else if (b.dataset.vr) turnView(b.dataset.vr);
});
document.addEventListener('pointerdown', e => { if (!$('vpop').hidden && !e.target.closest('#vbar')) toggleVpop(false); });

// ---------- Gaussian meta ----------
// the Gaussian settings live in the save dialog (S.meta); S.note is the comment line of .xyz / name line of .mol
S.note = '';
function fillMeta() { if ($('saveDlg').classList.contains('open')) refreshSave(); }

// ---------- open ----------
let baseName = 'molecule';
function loadText(text, name) {
  if (/\.cif$/i.test(name || '') || /_atom_site_fract_x/.test(text)) { openCif(text, name); return; }
  try {
    const r = C.parseAuto(text, name);
    if (!r.mol.atoms.length) throw new Error(TR('原子が読み込めませんでした'));
    pushUndo(); S.mol = r.mol; S.meta = r.meta; S.sel = [];
    S.note = /\.(xyz|mol|sdf|mdl)$/i.test(name || '') && r.meta.title !== C.defaultMeta().title ? r.meta.title : '';
    fillMeta();
    if (name) baseName = name.replace(/\.[^.]+$/, '');
    build(); fitView(true); msg(TR`${name || TR('貼り付け')} を読み込みました（${r.mol.atoms.length} 原子）`);
  } catch (err) { msg(TR`読み込み失敗: ${TR(err.message)}`, true); }
}
$('bOpen').onclick = () => $('file').click();
$('file').onchange = async () => { const f = $('file').files[0]; if (f) loadText(await f.text(), f.name); $('file').value = ''; };
['dragenter', 'dragover'].forEach(t => vp.addEventListener(t, e => { e.preventDefault(); vp.classList.add('dragover'); }));
['dragleave', 'drop'].forEach(t => vp.addEventListener(t, e => { e.preventDefault(); vp.classList.remove('dragover'); }));
vp.addEventListener('drop', async e => { const f = e.dataTransfer.files[0]; if (f) loadText(await f.text(), f.name); });
document.addEventListener('paste', e => {
  if (inField(e) || $('saveDlg').classList.contains('open')) return;
  const t = e.clipboardData && e.clipboardData.getData('text');
  e.preventDefault();
  if (t && t.trim()) {
    if (/_atom_site_fract_x/.test(t)) { openCif(t, ''); return; }
    if (MARKS.test(t)) { try { const F = fragFromText(t); setClip(F); pasteFrag(F); return; } catch { } }
    if (/^[^\s]+$/.test(t.trim()) && !/^\d+$/.test(t.trim()) && window.MBopenSketch) { window.MBopenSketch(t.trim()); return; }
    if (!S.mol.atoms.length) { loadText(t, ''); return; }
    let F = null; try { F = fragFromText(t); } catch { }
    if (F) { setClip(F); pasteFrag(F); return; }
  }
  if (S.clip) pasteFrag(S.clip);
});

// ---------- CIF ----------
let cifState = null;
function openCif(text, name) {
  let blocks;
  try { blocks = CIF.read(text); } catch (err) { msg(TR`CIF の読み込み失敗: ${TR(String(err.message))}`, true); return; }
  cifState = { blocks, name, k: 0 };
  $('cifBlock').innerHTML = blocks.length > 1 ? `<label class="field">データブロック<select class="hb" id="cifSel">${blocks.map((b, i) => `<option value="${i}">${TR`${esc(b.name || TR('(名前なし)'))} — ${b.atoms.length} 原子`}</option>`).join('')}</select></label>` : '';
  if (blocks.length > 1) $('cifSel').onchange = () => { cifState.k = +$('cifSel').value; cifFill(); };
  cifFill(); $('cifDlg').classList.add('open');
}
function cifFill() {
  const d = cifState.blocks[cifState.k], dis = CIF.disorder(d);
  $('cifInfo').innerHTML = TR`${esc(d.name)}${d.sg ? TR`・空間群 ${esc(d.sg)}` : ''}・対称操作 ${d.ops.length}・非対称単位 ${d.atoms.length} 原子${d.formula ? TR`・${esc(d.formula)}` : ''}${d.noOps ? '<br><b>対称操作が書かれていないため P1 として扱います</b>' : ''}`;
  if (!dis.length) { $('cifDis').innerHTML = '<p class="muted" style="margin:4px 0">ディスオーダー（PART）はありません。</p>'; return; }
  const pos = [...new Set(dis.flatMap(g => g.parts.filter(p => p.part > 0).map(p => p.part)))].sort((a, b) => a - b);
  const neg = dis.some(g => g.parts.some(p => p.part < 0));
  $('cifDis').innerHTML = `<h2 style="margin:6px 0 2px;font-size:13px">ディスオーダー</h2>
    <table><thead><tr><th>グループ</th><th>PART</th><th class="n">原子数</th><th class="n">占有率</th></tr></thead><tbody>
    ${dis.map(g => g.parts.map((p, i) => `<tr><td>${i ? '' : esc(g.asm === '*' ? '—' : g.asm)}</td><td>${p.part}</td><td class="n">${p.n}</td><td class="n">${p.occ.toFixed(3)}</td></tr>`).join('')).join('')}</tbody></table>
    <div class="radios">
      <label><input type="radio" name="cifCh" value="major" checked>メジャー（占有率の高い方）</label>
      <label><input type="radio" name="cifCh" value="minor">マイナー</label>
      ${pos.map(p => `<label><input type="radio" name="cifCh" value="${p}">PART ${p}</label>`).join('')}
      <label><input type="radio" name="cifCh" value="all">すべて（重なったまま）</label>
    </div>
    ${neg ? '<p class="muted" style="margin:6px 0 0">負の PART（対称要素上のディスオーダー）は、対称操作で重なる側を除いて 1 つの配向だけを残します。</p>' : ''}`;
}
$('cifCancel').onclick = () => { $('cifDlg').classList.remove('open'); cifState = null; };
$('cifOk').onclick = () => {
  const d = cifState.blocks[cifState.k];
  const ch = (document.querySelector('input[name=cifCh]:checked') || { value: 'major' }).value;
  try {
    const r = CIF.build(d, { choice: /^\d+$/.test(ch) ? +ch : ch, largestOnly: $('cifLargest').checked });
    pushUndo(); S.mol = r.mol; S.sel = [];
    if ($('cifFreeze').checked) C.freezeHeavy(S.mol);
    S.meta = C.defaultMeta(); S.meta.title = (d.name || cifState.name || 'from CIF'); fillMeta();
    baseName = (cifState.name || d.name || 'molecule').replace(/\.[^.]+$/, '');
    $('cifDlg').classList.remove('open'); cifState = null;
    build(); fitView(true);
    const dropped = $('cifLargest').checked && r.components.length > 1 ? TR`（除いたもの: ${r.components.slice(1).join(', ')}）` : r.components.length > 1 ? TR`（${r.components.length} 個の分子: ${r.components.join(', ')}）` : '';
    msg(TR`CIF から ${C.formula(S.mol)} を作りました${dropped}${r.capped ? TR('。原子数の上限に達したため途中で止めました（高分子・ネットワーク構造の可能性）') : ''}`, r.capped);
  } catch (err) { $('cifNote').textContent = err.message; }
};

// ---------- save ----------
function outText() {
  if (S.fmt === 'gjf') return C.writeGjf(S.mol, S.meta);
  if (S.fmt === 'xyz') return C.writeXYZ(S.mol, S.note);
  return C.writeMol(S.mol, S.note);
}
function refreshSave() {
  $('saveG').hidden = S.fmt !== 'gjf'; $('saveX').hidden = S.fmt === 'gjf';
  $('sNoteLbl').textContent = S.fmt === 'xyz' ? TR('コメント（2 行目）') : TR('名前（1 行目）');
  $('sRoute').value = S.meta.route; $('sCharge').value = S.meta.charge; $('sMult').value = S.meta.mult;
  $('sLink').value = (S.meta.link0 || []).join('\n'); $('sTitle').value = S.meta.title; $('sConn').checked = C.hasConn(S.meta.route);
  $('sNote').value = S.note;
  $('outText').value = outText();
  $('fname').value = baseName + '.' + S.fmt;
  $('fmtSeg').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.f === S.fmt)));
}
$('bSave').onclick = () => { if (!S.mol.atoms.length) { msg(TR('原子がありません'), true); return; } refreshSave(); $('saveNote').textContent = ''; $('saveDlg').classList.add('open'); };
['sRoute', 'sCharge', 'sMult', 'sLink', 'sTitle', 'sNote'].forEach(id => $(id).addEventListener('input', () => {
  S.meta.route = $('sRoute').value; S.meta.charge = parseInt($('sCharge').value || '0', 10); S.meta.mult = parseInt($('sMult').value || '1', 10);
  S.meta.link0 = $('sLink').value.split('\n'); S.meta.title = $('sTitle').value; S.note = $('sNote').value;
  $('sConn').checked = C.hasConn(S.meta.route); $('outText').value = outText();
}));
// the checkbox only adds / removes geom=connectivity in the route, so the route stays the single source of truth
$('sConn').addEventListener('change', () => { S.meta.route = C.setConn(S.meta.route, $('sConn').checked); $('sRoute').value = S.meta.route; $('outText').value = outText(); });
$('fmtSeg').onclick = e => { const b = e.target.closest('button'); if (b) { S.fmt = b.dataset.f; refreshSave(); } };
$('bClose').onclick = () => $('saveDlg').classList.remove('open');
$('saveDlg').addEventListener('click', e => { if (e.target === $('saveDlg')) $('saveDlg').classList.remove('open'); });
$('bCopy').onclick = async () => {
  try { await navigator.clipboard.writeText($('outText').value); $('saveNote').textContent = TR('コピーしました'); }
  catch { $('outText').select(); $('saveNote').textContent = TR('選択しました。Ctrl+C でコピーしてください'); }
};
let dlCap = null;
if (window.claude && typeof window.claude.use === 'function') window.claude.use('downloads').then(d => { dlCap = d; }).catch(() => {});
$('bDl').onclick = async () => {
  const name = $('fname').value || 'molecule.' + S.fmt, data = $('outText').value.replace(/\n/g, '\r\n');
  if (dlCap) {
    try { await dlCap.save({ filename: name, data }); $('saveNote').textContent = TR('保存しました'); }
    catch (err) {
      if (err && err.code === 'rejected_extension') { // this viewer only accepts common extensions: save as .txt
        try { await dlCap.save({ filename: name + '.txt', data }); $('saveNote').textContent = TR`この画面では .${name.split('.').pop()} を直接保存できないため「${name}.txt」として保存しました。末尾の .txt を消して使ってください`; }
        catch { $('saveNote').textContent = TR('保存されませんでした。「コピー」も使えます'); }
      } else $('saveNote').textContent = TR('保存されませんでした。「コピー」も使えます');
    }
    return;
  }
  try {
    const blob = new Blob([$('outText').value.replace(/\n/g, '\r\n')], { type: 'text/plain' });
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = $('fname').value || 'molecule.' + S.fmt;
    document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    $('saveNote').textContent = TR('ダウンロードを開始しました（始まらない場合は「コピー」を使ってください）');
  } catch { $('saveNote').textContent = TR('この環境ではダウンロードできません。「コピー」を使ってください'); }
};

// ---------- copy & paste ----------
const MARK = 'Kumitate-fragment', MARKS = /(Kumitate|MolBuilder)-fragment/;
function clipText(F) {
  const lines = [String(F.atoms.length), MARK + ' ' + JSON.stringify({ bonds: F.bonds.map(b => [b.a, b.b, b.o]), caps: F.caps })];
  F.atoms.forEach(a => lines.push(a.el.padEnd(3) + a.p.map(x => x.toFixed(6).padStart(13)).join('')));
  return lines.join('\n') + '\n';
}
function setClip(F) {
  S.clip = F; S.pasteN = 0;
  const hs = F.atoms.map((a, i) => a.el === 'H' ? i : -1).filter(i => i >= 0);
  const leave = F.caps && F.caps.length ? F.caps[0] : (hs[0] ?? -1);
  const anchor = leave >= 0 ? (F.bonds.find(b => b.a === leave || b.b === leave) || {}) : {};
  S.clipFrag = orientFrag({ key: 'clip', label: TR`${C.formula({ atoms: F.atoms })}（${F.atoms.length} 原子）`, group: 'clip',
    atoms: F.atoms.map(a => ({ el: a.el, p: a.p.slice() })), bonds: F.bonds.map(b => ({ ...b })), leave, anchor: leave >= 0 ? (anchor.a === leave ? anchor.b : anchor.a) : 0 });
  delete S.site.clip;
}
function copySel() {
  if (!S.sel.length) return null;
  const F = C.extractFragment(S.mol, S.sel, true); setClip(F);
  msg(TR`${S.sel.length} 原子をコピーしました${F.caps.length ? TR`（切れた結合 ${F.caps.length} か所に H を付加）` : ''}`);
  return clipText(F);
}
function cutSel(quiet) {
  if (!S.sel.length) return null;
  const t = copySel();
  pushUndo(); C.cutAndCap(S.mol, S.sel); S.sel = []; build(); renderCtx();
  if (!quiet) msg(TR('切り取りました（切れた位置には H を補いました）'));
  return t;
}
function pasteFrag(F) {
  if (!F || !F.atoms.length) return;
  const R = viewRot(), ex = [R[0][0], R[1][0], R[2][0]];
  // put the copy just to the right (on screen) of everything already there
  const fx = Math.min(...F.atoms.map(a => V.dot(a.p, ex)));
  const mx = S.mol.atoms.length ? Math.max(...S.mol.atoms.map(a => V.dot(a.p, ex))) : fx - 2;
  pushUndo();
  const idx = C.insertFragment(S.mol, F, V.mul(ex, mx - fx + 2));
  if (S.mode !== 'view') { S.mode = 'view'; renderRail(); }
  S.sel = idx; build(); renderCtx();
  const r = vp.getBoundingClientRect();
  if (idx.some(i => { const [x, y] = screenOf(i); return x < r.left || x > r.right || y < r.top || y > r.bottom; })) fitView(false);
  msg(TR('貼り付けました。選択中の原子をドラッグで移動、Shift+ドラッグで回転できます'));
}
function selAction(a) {
  const P = S.mol.atoms;
  if (a === 'all') S.sel = P.map((x, i) => i);
  else if (a === 'none') S.sel = [];
  else if (a === 'inv') { const had = new Set(S.sel); S.sel = P.map((x, i) => i).filter(i => !had.has(i)); msg(TR`選択を反転しました（${S.sel.length} 原子）`); }
  else if (a === 'comp') S.sel = [...new Set(S.sel.flatMap(i => C.component(S.mol, i)))];
  else if (a === 'branch') {
    const part = C.branch(S.mol, S.sel[1], S.sel[0]);
    if (!part) { msg(TR('環の中の結合なので片側を決められません'), true); return; }
    S.sel = part; msg(TR`${part.length} 原子を選択しました`);
  }
  else if (a === 'cut') { cutSel(); return; }
  else if (a === 'frz' || a === 'unfrz') { pushUndo(); C.setFrozen(S.mol, S.sel, a === 'frz'); msg(a === 'frz' ? TR`${S.sel.length} 原子を固定しました` : TR`${S.sel.length} 原子の固定を解除しました`); }
  else if (a === 'toxy') { pushUndo(); C.planeToXY(S.mol, S.sel); build(); fitView(true); msg(TR('選んだ原子の平面を XY 面（法線 = Z）、重心を原点にしました。Gaussian では nosymm を付けるとこの向きのまま計算されます')); renderCtx(); return; }
  else if (a === 'bq0' || a === 'bq1' || a === 'elc') {
    const c = C.centroid(S.mol, S.sel); pushUndo();
    if (a === 'bq1') { const nv = C.ringNormal(S.mol, S.sel); C.addAtomAt(S.mol, 'Bq', V.add(c, nv)); C.addAtomAt(S.mol, 'Bq', V.sub(c, nv)); msg(TR`重心から法線方向 ±1 Å に Bq を置きました（${S.sel.length} 原子の最小二乗平面）`); }
    else { const e = a === 'bq0' ? 'Bq' : S.elem; const k = C.addAtomAt(S.mol, e, c); msg(TR`${S.sel.length} 原子の重心に ${e}${k + 1} を置きました`); }
    build(); renderCtx(); return;
  }
  else if (a === 'attachCopy' || a === 'attachMove') {
    if (a === 'attachMove') cutSel(true); else copySel();
    S.frag = 'clip'; S.sel = []; S.mode = 'frag'; renderRail(); renderCtx(); build();
    msg(a === 'attachMove' ? TR('外しました（元の位置は H に戻しました）。付けたい位置の H をクリックしてください') : TR('付けたい位置の H をクリックしてください（何か所でも付けられます）'));
    return;
  }
  else if (a === 'box') { S.boxMode = !S.boxMode; msg(S.boxMode ? TR('範囲選択: ドラッグで囲んだ原子を選択します（回転するには解除）') : TR('範囲選択を解除しました')); }
  else if (a === 'copy') { const t = copySel(); if (t && navigator.clipboard) navigator.clipboard.writeText(t).catch(() => {}); }
  else if (a === 'paste') { pasteFrag(S.clip); return; }
  else if (a === 'dup') { copySel(); pasteFrag(S.clip); return; }
  else if (a === 'del') { pushUndo(); C.deleteAtoms(S.mol, S.sel); S.sel = []; }
  build(); renderCtx();
}
const inField = e => e.target && e.target.closest && e.target.closest('input,textarea,select');
document.addEventListener('copy', e => {
  if (inField(e) || !S.sel.length || $('saveDlg').classList.contains('open')) return;
  const t = copySel(); if (!t) return;
  e.clipboardData.setData('text/plain', t); e.preventDefault(); renderCtx();
});
document.addEventListener('cut', e => {
  if (inField(e) || !S.sel.length || $('saveDlg').classList.contains('open')) return;
  const t = cutSel(); e.clipboardData.setData('text/plain', t); e.preventDefault();
});
function fragFromText(t) {
  const L = t.replace(/\r/g, '').split('\n');
  const mk = (L[1] || '').match(/^(Kumitate|MolBuilder)-fragment/);
  if (mk) {
    const meta = JSON.parse(L[1].slice(mk[0].length));
    const n = +L[0], atoms = [];
    for (let i = 0; i < n; i++) { const q = L[2 + i].trim().split(/\s+/); atoms.push({ el: q[0], p: [+q[1], +q[2], +q[3]] }); }
    return { atoms, bonds: meta.bonds.map(b => ({ a: b[0], b: b[1], o: b[2] })), caps: meta.caps || [] };
  }
  const r = C.parseAuto(t, ''); if (!r.mol.atoms.length) return null;
  return { atoms: r.mol.atoms, bonds: r.mol.bonds, caps: [] };
}

// ---------- help ----------
$('bHelp').onclick = () => $('helpDlg').classList.add('open');
$('helpClose').onclick = () => $('helpDlg').classList.remove('open');
document.querySelectorAll('.modal').forEach(md => md.addEventListener('click', e => { if (e.target === md && md.id !== 'skDlg') md.classList.remove('open'); }));

// ---------- snapshot (PNG) ----------
function snapshot(scale, bg, withLabels, withSel) {
  const w = vp.clientWidth, h = vp.clientHeight, pr = renderer.getPixelRatio();
  const hidden = [];
  if (!withSel) molG.children.forEach(o => { if (o.userData.overlay && o.visible) { o.visible = false; hidden.push(o); } });
  const hv = hover.visible; hover.visible = false;
  const gz = $('gizmo').style.display;
  const clearCol = renderer.getClearColor(new THREE.Color()), clearA = renderer.getClearAlpha();
  if (bg === 'none') renderer.setClearColor(0x000000, 0);
  else if (bg === 'white') renderer.setClearColor(0xffffff, 1);
  else if (bg === 'black') renderer.setClearColor(0x000000, 1);
  renderer.setPixelRatio(scale); renderer.setSize(w, h, false);
  renderer.render(scene, camera);
  const W = renderer.domElement.width, H = renderer.domElement.height;
  const out = document.createElement('canvas'); out.width = W; out.height = H;
  const g = out.getContext('2d'); g.drawImage(renderer.domElement, 0, 0);
  if (withLabels) {
    const light = bg === 'white' || (bg === 'current' && S.light) || (bg === 'none' && S.light);
    labelPool.forEach(d => {
      if (d.style.display === 'none' || !d.textContent) return;
      const sel = d.className === 's'; if (sel && !withSel) return;
      const x = parseFloat(d.style.left) * scale, y = parseFloat(d.style.top) * scale, fs = (sel ? 11 : 12) * scale;
      g.font = `600 ${fs}px system-ui, sans-serif`; g.textAlign = 'center'; g.textBaseline = 'middle';
      if (sel) { const tw = g.measureText(d.textContent).width; g.fillStyle = '#2f5bea'; g.fillRect(x + 8 * scale, y - fs * 1.9, tw + 12 * scale, fs * 1.6); g.fillStyle = '#fff'; g.fillText(d.textContent, x + 14 * scale + tw / 2, y - fs * 1.1); return; }
      g.lineWidth = 3 * scale; g.strokeStyle = light ? '#ffffff' : '#000000'; g.strokeText(d.textContent, x, y);
      g.fillStyle = light ? '#111111' : '#ffffff'; g.fillText(d.textContent, x, y);
    });
  }
  // restore
  renderer.setClearColor(clearCol, clearA); renderer.setPixelRatio(pr); renderer.setSize(w, h, false);
  hidden.forEach(o => { o.visible = true; }); hover.visible = hv; $('gizmo').style.display = gz; needs = true;
  return new Promise(res => out.toBlob(res, 'image/png'));
}
$('bShot').onclick = () => { if (!S.mol.atoms.length) { msg(TR('原子がありません'), true); return; } $('shotNote').textContent = ''; $('shotDlg').classList.add('open'); };
$('shotClose').onclick = () => $('shotDlg').classList.remove('open');
const shotArgs = () => [+$('shotScale').value, $('shotBg').value, $('shotLabels').checked, $('shotSel').checked];
$('shotSave').onclick = async () => {
  const blob = await snapshot(...shotArgs()); const name = `${baseName || 'kumitate'}.png`;
  if (dlCap) { try { await dlCap.save({ filename: name, data: blob }); $('shotNote').textContent = TR('保存しました'); } catch { $('shotNote').textContent = TR('保存されませんでした。「コピー」も使えます'); } return; }
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 3000);
  $('shotNote').textContent = TR`保存しました（${(blob.size / 1024).toFixed(0)} KB）`;
};
$('shotCopy').onclick = async () => {
  try { const blob = await snapshot(...shotArgs()); await navigator.clipboard.write([new ClipboardItem({ 'image/png': blob })]); $('shotNote').textContent = TR('クリップボードにコピーしました（スライドなどに貼り付けられます）'); }
  catch { $('shotNote').textContent = TR('この環境では画像をコピーできません。「保存」を使ってください'); }
};

// ---------- keyboard ----------
document.addEventListener('keydown', e => {
  if (e.target.closest && e.target.closest('input,textarea,select')) return;
  const k = e.key.toLowerCase();
  if ((e.ctrlKey || e.metaKey) && k === 'z' && !e.shiftKey) { e.preventDefault(); undo(); }
  else if ((e.ctrlKey || e.metaKey) && (k === 'y' || (k === 'z' && e.shiftKey))) { e.preventDefault(); redo(); }
  else if ((e.ctrlKey || e.metaKey) && k === 'i') { e.preventDefault(); if (S.mode !== 'view') { S.mode = 'view'; renderRail(); } selAction('inv'); }
  else if ((e.ctrlKey || e.metaKey) && k === 'a') { e.preventDefault(); if (S.mode !== 'view') { S.mode = 'view'; renderRail(); } selAction('all'); }
  else if ((e.ctrlKey || e.metaKey) && k === 's') { e.preventDefault(); $('bSave').click(); }
  else if ((e.ctrlKey || e.metaKey) && k === 'o') { e.preventDefault(); $('file').click(); }
  else if (k === 'escape') { const open = document.querySelector('.modal.open'); if (!$('vpop').hidden) toggleVpop(false); else if (open) open.classList.remove('open'); else { S.sel = []; build(); renderCtx(); } }
  else if (e.key === '?') { e.preventDefault(); $('helpDlg').classList.add('open'); }
  else if (e.ctrlKey || e.metaKey || e.altKey || document.querySelector('.modal.open')) return;
  else if (/^[1-7]$/.test(k)) setMode(MODES[+k - 1].k);
  else if (k === 'f') fitView(false);
  else if (k === 'x' || k === 'y' || k === 'z') lookAlong((e.shiftKey ? '-' : '+') + k);
  else if (k.startsWith('arrow')) { e.preventDefault(); const d = k.slice(5); turnView(e.shiftKey && (d === 'left' || d === 'right') ? (d === 'left' ? 'ccw' : 'cw') : { left: 'l', right: 'r', up: 'u', down: 'd' }[d]); }
  else if (k === 'n') { $('cNum').checked = !$('cNum').checked; $('cNum').onchange(); }
  else if (k === 'e') { $('cSym').checked = !$('cSym').checked; $('cSym').onchange(); }
  else if (k === 'b') $('bBg').click();
  else if (k === 'p') $('bShot').click();
  else if ((k === 'delete' || k === 'backspace') && S.mode === 'view' && S.sel.length) { e.preventDefault(); pushUndo(); C.deleteAtoms(S.mol, S.sel); S.sel = []; build(); }
});

// ---------- language ----------
function langBtn() { $('bLang').textContent = I18N.lang === 'en' ? '日本語' : 'English'; }
$('bLang').onclick = () => I18N.setLang(I18N.lang === 'en' ? 'ja' : 'en');
I18N.onChange(() => {
  langBtn(); renderRail(); renderCtx(); build(); runSym(); msg('');
});
langBtn();

// ---------- NICS: ghost atoms at ring centres, scans and 2D grids ----------
S.nScan = 'z';
const realIdx = () => S.mol.atoms.map((a, i) => C.GHOST(a.el) ? -1 : i).filter(i => i >= 0);
const fmt = (x, d = 2) => (+x).toFixed(d).replace(/\.?0+$/, '');
function nicsTarget() {
  const P = S.mol.atoms, sel = S.sel.filter(i => i < P.length && !C.GHOST(P[i].el));
  if (sel.length >= 3) return { idx: sel, sel: true, label: TR`対象: 選択した ${sel.length} 原子（${C.formula({ atoms: sel.map(i => P[i]) })}）の平面` };
  const real = realIdx(), heavy = real.filter(i => P[i].el !== 'H'), idx = heavy.length >= 3 ? heavy : real;
  return { idx, sel: false, label: idx.length >= 3 ? TR`対象: 分子全体（H 以外 ${idx.length} 原子）の平均平面。下の環を押すか、選択ツールで 3 原子以上を選ぶと、そこが対象になります。` : TR('3 原子以上ある分子で使えます。') };
}
let ringCache = { key: '', rings: [] };
function molRings() {
  if (realIdx().length > 800) return [];
  const key = S.mol.atoms.map(a => a.el).join() + '|' + S.mol.bonds.map(b => b.a + '-' + b.b + ':' + b.o).join();
  if (ringCache.key !== key) ringCache = { key, rings: C.rings(S.mol, 24) };
  return ringCache.rings;
}
function ringLabel(r) {
  const P = S.mol.atoms, het = r.filter(i => P[i].el !== 'C'), k = het.length ? Math.min(...het) : Math.min(...r);
  return TR`${r.length}員環 · ${P[k].el}${k + 1}`;
}
const axName = v => v[0] === 1 ? 'X' : v[1] === 1 ? 'Y' : v[2] === 1 ? 'Z' : null;
const needsAlign = idx => C.nicsFrame(S.mol, idx).n[2] !== 1;
function gridOpts() {
  return { plane: $('nPlane').value, h: +$('ngH').value || 0, step: +$('ngStep').value, margin: Math.max(0, +$('ngMargin').value || 0), half: Math.max(0.1, +$('ngHalf').value || 4) };
}
function gridPlan(T) { // the grid as it would be placed (on a copy aligned to XY when that box is ticked)
  let m = S.mol;
  if ($('ngAlign').checked && needsAlign(T.idx)) { m = C.clone(S.mol); C.alignPlaneXY(m, T.idx); }
  const o = gridOpts();
  if (!(o.step >= 0.05)) return { err: TR('間隔は 0.05 Å 以上にしてください') };
  if (!$('ngSym').checked) return { ...C.nicsGridPoints(m, T.idx, o), m };
  const g = C.nicsGridSym(m, T.idx, o, S.tol);
  return { ...g, full: g.pts.length, pts: g.reps.map(k => g.pts[k]), m, sym: true, region: symRegion(g) };
}
// describe the kept region of a symmetry-reduced grid as simple inequalities on its two grid axes
function symRegion(g) {
  if (g.nOps < 2 || !g.reps.length) return '';
  const [A1, A2] = g.axes, a = axName(A1) || 'a', b = axName(A2) || 'b', c = g.frame.c;
  const co = g.reps.map(k => { const d = V.sub(g.pts[k], c); return [V.dot(d, A1), V.dot(d, A2)]; });
  const conds = [];
  if (co.every(p => p[0] >= -1e-6)) conds.push(`${a.toLowerCase()} ≥ 0`);
  if (co.every(p => p[1] >= -1e-6)) conds.push(`${b.toLowerCase()} ≥ 0`);
  if (co.every(p => p[0] >= p[1] - 1e-6)) conds.push(`${a.toLowerCase()} ≥ ${b.toLowerCase()}`);
  return conds.join(', ');
}
function scanPlan(T) {
  if (S.nScan === 'z') {
    const from = +$('nzFrom').value, to = +$('nzTo').value, step = +$('nzStep').value;
    if (!(step > 0)) return { err: TR('間隔を正の値にしてください') };
    if (!(to >= from)) return { err: TR('終了は開始以上にしてください') };
    return { pts: C.nicsScanPoints(S.mol, T.idx, { from, to, step, both: $('nzBoth').checked }) };
  }
  const P = S.mol.atoms;
  if (S.sel.length !== 2) return { err: TR('線の両端になる 2 原子（環の中心の Bq など）を選んでください') };
  const step = +$('nxStep').value; if (!(step > 0)) return { err: TR('間隔を正の値にしてください') };
  const plane = realIdx().filter(i => P[i].el !== 'H');
  return { pts: C.nicsLinePoints(S.mol, P[S.sel[0]].p, P[S.sel[1]].p, plane.length >= 3 ? plane : realIdx(), { h: +$('nxH').value || 0, step, ext: Math.max(0, +$('nxExt').value || 0) }) };
}
function updateNics() {
  if (S.tab !== 'nics') return;
  const P = S.mol.atoms, T = nicsTarget(), ok = T.idx.length >= 3;
  $('nTarget').textContent = T.label;
  const R = ok ? molRings() : [], key = [...S.sel].sort((a, b) => a - b).join();
  $('nRingBox').innerHTML = R.length ? `<div class="rings" role="group" aria-label="環を選ぶ">${R.slice(0, 40).map((r, k) => `<button data-ring="${k}" aria-pressed="${[...r].sort((a, b) => a - b).join() === key}" title="${esc(r.map(i => P[i].el + (i + 1)).join('–'))}">${esc(ringLabel(r))}</button>`).join('')}</div>${R.length > 40 ? `<div class="muted">${TR`ほか ${R.length - 40} 環（選択ツールで選べます）`}</div>` : ''}` : '';
  $('nAllRings').hidden = !R.length;
  document.querySelectorAll('#nics [data-n]').forEach(b => { if (b.dataset.n !== 'clr') b.disabled = !ok; });
  // scan
  $('nScanZ').hidden = S.nScan !== 'z'; $('nScanXY').hidden = S.nScan !== 'xy';
  document.querySelectorAll('#nScanMode [data-v]').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.v === S.nScan)));
  const sp = ok ? scanPlan(T) : { err: '' };
  $('nScanNote').textContent = sp.err || TR`${sp.pts.length} 点`;
  $('nScanNote').classList.toggle('warnt', !!sp.err);
  document.querySelector('#nics [data-n=scan]').disabled = !ok || !!sp.err || !sp.pts.length;
  // grid
  const al = $('ngAlign').checked, f = ok ? C.nicsFrame(S.mol, T.idx) : null;
  const [U, Vn, N] = al || !f ? ['X', 'Y', 'Z'] : [axName(f.u), axName(f.v), axName(f.n)];
  const nm = (a, b) => a && b ? TR`${a}${b} 面` : '';
  const O = $('nPlane').options;
  O[0].text = nm(U, Vn) ? TR`分子面に平行（${nm(U, Vn)}）` : TR('分子面に平行');
  O[1].text = nm(U, N) ? TR`分子面に垂直（${nm(U, N)}）` : TR('分子面に垂直（1）');
  O[2].text = nm(Vn, N) ? TR`分子面に垂直（${nm(Vn, N)}）` : TR('分子面に垂直（2）');
  const par = $('nPlane').value === 'par';
  $('nhLbl').textContent = par ? TR('高さ (Å)') : TR('面からのずれ (Å)');
  $('ngHalfF').hidden = par;
  const g = ok ? gridPlan(T) : { err: '' };
  let note = g.err || '', bad = !!g.err;
  if (!g.err) {
    const n = g.sym ? g.pts.length : g.n1 * g.n2;
    const fast = $('nPlane').value === 'pv' ? Vn : U;
    note = TR`${g.n1} × ${g.n2} = ${n} 点${fast ? TR`（${fast} が速く変わる順に並べます）` : ''}`;
    if (g.sym) {
      const n0 = g.full;
      if (g.inexact) { note = TR`${g.n1} × ${g.n2} = ${n0} 点。分子が厳密には対称ではないため減らせません（最大 ${g.maxDev.toFixed(3)} Å のずれ）。先に「対称性」タブで対称化してください`; bad = true; }
      else if (g.nOps < 2) note = TR`${g.n1} × ${g.n2} = ${n0} 点。この向き・配置では対称性で点を減らせません（「対称性」タブで対称化と標準配向をすると減らせることがあります）`;
      else {
        note = TR`${g.n1} × ${g.n2} = ${n0} 点 → 点群 ${g.pg} の ${g.nOps} 操作で ${n} 点（約 1/${(n0 / n).toFixed(1)}）。残す範囲: ${g.region}`;
        if (g.maxDev > 1e-3) { note += TR`。分子が厳密には対称ではありません（最大 ${g.maxDev.toFixed(3)} Å のずれ）。先に「対称性」タブで対称化してください`; bad = true; }
      }
    }
    if (n > 20000 || (g.sym && !g.full)) { note = TR`${Math.max(n, g.n1 * g.n2)} 点は多すぎます（上限 20000）。間隔を広げてください`; bad = true; }
    else if (n > 3000) note += TR('。点が多いと NMR 計算が重くなります');
  }
  $('nGridNote').textContent = note; $('nGridNote').classList.toggle('warnt', bad);
  document.querySelector('#nics [data-n=grid]').disabled = !ok || bad;
  const ng = P.filter(a => C.GHOST(a.el)).length;
  $('nCount').textContent = ng ? TR`Bq ${ng} 個` : TR('Bq はありません');
  document.querySelector('#nics [data-n=clr]').disabled = !ng;
}
function addBq(pts) { for (const p of pts) C.addAtomAt(S.mol, 'Bq', p); }
$('nics').addEventListener('click', e => {
  const rb = e.target.closest('[data-ring]');
  if (rb) {
    const r = molRings()[+rb.dataset.ring]; if (!r) return;
    if (S.mode !== 'view') { S.mode = 'view'; renderRail(); }
    S.sel = r.slice(); renderCtx(); build(); msg(TR`${ringLabel(r)} を選択しました（${r.map(i => S.mol.atoms[i].el + (i + 1)).join('–')}）`); return;
  }
  const sb = e.target.closest('#nScanMode [data-v]'); if (sb) { S.nScan = sb.dataset.v; updateNics(); return; }
  const b = e.target.closest('[data-n]'); if (!b || b.disabled) return;
  const k = b.dataset.n, T = nicsTarget(), P = S.mol.atoms, n0 = P.length;
  if (k === 'clr') {
    const g = P.map((a, i) => C.GHOST(a.el) ? i : -1).filter(i => i >= 0); if (!g.length) return;
    pushUndo(); C.deleteAtoms(S.mol, g); S.sel = []; build(); renderCtx(); msg(TR`Bq を ${g.length} 個削除しました`); return;
  }
  if (k === 'xy') { pushUndo(); C.alignPlaneXY(S.mol, T.idx); build(); fitView(true); msg(T.sel ? TR`選択した原子の平面を XY 面（法線 = Z）、重心を原点にしました。nosymm で計算すると zz 成分が面に垂直な成分になります` : TR`分子全体の平面を XY 面（法線 = Z）、重心を原点にしました。nosymm で計算すると zz 成分が面に垂直な成分になります`); return; }
  if (k === 'c0' || k === 'c1') {
    const f = C.nicsFrame(S.mol, T.idx); pushUndo();
    addBq(k === 'c0' ? [f.c] : [V.add(f.c, f.n), V.sub(f.c, f.n)]);
    msg(k === 'c0' ? TR`重心に Bq${n0 + 1} を置きました` : TR`重心から法線方向 ±1 Å に Bq${n0 + 1}, Bq${n0 + 2} を置きました`);
  }
  else if (k === 'all0' || k === 'all1') {
    const R = molRings(); pushUndo();
    for (const r of R) { const f = C.nicsFrame(S.mol, r); addBq(k === 'all0' ? [f.c] : [V.add(f.c, f.n), V.sub(f.c, f.n)]); }
    msg(k === 'all0' ? TR`${R.length} 個の環の重心に Bq を置きました（Bq${n0 + 1}〜Bq${S.mol.atoms.length}）` : TR`${R.length} 個の環の重心から ±1 Å に Bq を置きました（Bq${n0 + 1}〜Bq${S.mol.atoms.length}）`);
  }
  else if (k === 'scan') {
    const sp = scanPlan(T); if (sp.err || !sp.pts.length) { msg(sp.err, true); return; }
    pushUndo(); addBq(sp.pts);
    msg(TR`${S.nScan === 'z' ? 'NICS-Z' : 'NICS-XY'} scan: Bq${n0 + 1}〜Bq${S.mol.atoms.length}（${sp.pts.length} 点）を置きました`);
  }
  else if (k === 'grid') {
    const g = gridPlan(T); if (g.err || !g.pts.length) { msg(g.err || TR('グリッドを作れませんでした'), true); return; }
    pushUndo(); const aligned = g.m !== S.mol;
    if (aligned) S.mol = g.m;
    addBq(g.pts); build(); renderCtx();
    if (aligned || $('nPlane').value === 'par') fitView(aligned);
    if (g.sym && g.nOps > 1) msg(TR`2D NICS: ${g.n1} × ${g.n2} = ${g.full} 点のうち、対称的に独立な ${g.pts.length} 点（${g.region}）に Bq${n0 + 1}〜Bq${S.mol.atoms.length} を置きました${aligned ? TR('。分子面を XY 面に合わせてあります') : ''}`);
    else msg(TR`2D NICS: ${g.n1} × ${g.n2} = ${g.pts.length} 点（Bq${n0 + 1}〜Bq${S.mol.atoms.length}）を置きました${aligned ? TR('。分子面を XY 面に合わせてあります') : ''}`);
    return;
  }
  build(); renderCtx();
});
// the parallel plane keeps its height and the perpendicular planes their own offset (0 = through the centroid)
const ngHv = { par: 1, perp: 0 }; let ngKind = 'par';
$('nPlane').addEventListener('change', () => {
  const k = $('nPlane').value === 'par' ? 'par' : 'perp'; if (k === ngKind) return;
  ngHv[ngKind] = +$('ngH').value || 0; ngKind = k; $('ngH').value = ngHv[k];
});
$('nics').addEventListener('input', e => { if (e.target.matches('input,select')) updateNics(); });
$('nics').addEventListener('change', e => { if (e.target.matches('input,select')) updateNics(); });

// ---------- start: a sample molecule (n-butane) to try the dihedral tool on ----------
(function start() {
  const m = C.empty();
  C.placeFragment(m, C.elementFragment('C', 'tet'), [0, 0, 0], null);
  C.attachFragment(m, 1, C.elementFragment('C', 'tet'));
  let h = m.atoms.findIndex((a, i) => a.el === 'H' && C.nbrs(m, i)[0] === 4); C.attachFragment(m, h, C.elementFragment('C', 'tet'));
  h = m.atoms.findIndex((a, i) => a.el === 'H' && C.nbrs(m, i)[0] === 0); C.attachFragment(m, h, C.elementFragment('C', 'tet'));
  S.mol = m; S.meta.title = 'n-butane'; baseName = 'butane';
  let t0 = 'edit'; try { t0 = localStorage.getItem('kumitate.tab') || 'edit'; } catch (e) {}
  fillMeta(); setTab(document.querySelector(`#tabs [data-t="${t0}"]`) ? t0 : 'edit'); renderRail(); renderCtx(); build(); fitView(true);
  msg(TR('サンプル: n-ブタン。「二面角」で C–C–C–C を 4 つクリックして回してみてください'));
})();
// called by the structure-formula -> 3D dialog
window.MBinsert = (mol, add, charge) => {
  pushUndo();
  if (add && S.mol.atoms.length) { pasteFragNoUndo(mol); }
  else { S.mol = mol; S.sel = []; S.meta = C.defaultMeta(); S.meta.charge = charge || 0; S.meta.title = C.formula(mol); fillMeta(); baseName = C.formula(mol); build(); fitView(true); }
};
window.MBmsg = (t, w) => msg(t, w);
function pasteFragNoUndo(F) {
  const R = viewRot(), ex = [R[0][0], R[1][0], R[2][0]];
  const fx = Math.min(...F.atoms.map(a => V.dot(a.p, ex))), mx = Math.max(...S.mol.atoms.map(a => V.dot(a.p, ex)));
  const idx = C.insertFragment(S.mol, F, V.mul(ex, mx - fx + 2));
  S.sel = idx; if (S.mode !== 'view') { S.mode = 'view'; renderRail(); } build(); renderCtx(); fitView(false);
}
window.MB = { S, C, build, setMode, renderCtx, depth(i) { const v = new THREE.Vector3(...S.mol.atoms[i].p); molG.localToWorld(v); v.project(camera); return v.z; }, screen(i) { const v = new THREE.Vector3(...S.mol.atoms[i].p); molG.localToWorld(v); v.project(camera); const r = renderer.domElement.getBoundingClientRect(); return [r.left + (v.x + 1) / 2 * r.width, r.top + (1 - v.y) / 2 * r.height]; } };
}
