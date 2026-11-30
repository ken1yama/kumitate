// ---------- Kumitate i18n ----------
// Japanese is the source text everywhere. English comes from I18N_EN, keyed by the Japanese text with runs of
// whitespace collapsed; {0}, {1}, ... stand for the values of a TR`...${x}...` template.
//  - TR`...` / TR('...') translate strings built in code (messages, labels with numbers in them).
//  - Static text in the page and anything later inserted as plain Japanese text (or in title / placeholder /
//    aria-label) is translated in place by a MutationObserver, so markup can stay in Japanese.
const I18N = (() => {
  const JA = /[ぁ-んァ-ヶ一-龠ー々・]/;
  const ATTRS = ['title', 'placeholder', 'aria-label', 'alt'];
  const D = new Map(Object.entries(typeof I18N_EN === 'object' ? I18N_EN : {}));
  // keys ending in a colon also work as prefixes ("Unknown variable: R1")
  const PREFIX = [...D.keys()].filter(k => /[:：]$/.test(k)).sort((a, b) => b.length - a.length);
  const missing = new Set(), listeners = [];
  let lang = '';
  try { lang = localStorage.getItem('kumitate.lang') || ''; } catch (e) {}
  if (lang !== 'ja' && lang !== 'en') lang = /^ja\b/i.test(navigator.language || '') ? 'ja' : 'en';

  const norm = s => s.replace(/\s+/g, ' ').trim();
  function look(key) {
    if (D.has(key)) return D.get(key);
    for (const p of PREFIX) if (key.startsWith(p)) {
      const rest = key.slice(p.length).trim(), r = JA.test(rest) ? look(rest) : rest;
      return r === undefined ? undefined : D.get(p) + ' ' + r;
    }
    return undefined;
  }
  function tr(text) { // one string, no placeholders filled in
    if (lang !== 'en' || !JA.test(text)) return text;
    const n = norm(text), t = look(n);
    if (t === undefined) { missing.add(n); return text; }
    return t;
  }
  function TR(s, ...v) {
    const key = Array.isArray(s) && s.raw ? s.map((q, i) => (i ? '{' + (i - 1) + '}' : '') + q).join('') : String(s);
    return tr(key).replace(/\{(\d+)\}/g, (m, i) => (+i < v.length ? String(v[+i]) : m));
  }

  // ---- in-place translation of the page ----
  const done = new WeakMap(); // text node -> [original, translated]; element -> {attr: [original, translated]}
  function trText(node) {
    const t = node.nodeValue; if (!t || !JA.test(t)) return;
    // data-en on the parent element gives the English for an ambiguous short label (e.g. 元素 = Element / Symbols)
    const n = norm(t), pe = node.parentElement, e = pe && pe.dataset.en && pe.childNodes.length === 1 ? pe.dataset.en : look(n);
    if (e === undefined) { missing.add(n); return; }
    const out = t.match(/^\s*/)[0] + e + t.match(/\s*$/)[0];
    done.set(node, [t, out]); node.nodeValue = out;
  }
  function trAttrs(el) {
    if (!el.getAttribute) return;
    for (const a of ATTRS) {
      const v = el.getAttribute(a); if (!v || !JA.test(v)) continue;
      const e = look(norm(v)); if (e === undefined) { missing.add(norm(v)); continue; }
      let o = done.get(el); if (!o) done.set(el, o = {});
      o[a] = [v, e]; el.setAttribute(a, e);
    }
  }
  const OFF = '[data-noi18n],script,style,textarea';
  const off = t => !t.parentElement || !!t.parentElement.closest(OFF);
  const skip = n => n.nodeType === 1 && (/^(SCRIPT|STYLE)$/.test(n.nodeName) || n.hasAttribute('data-noi18n'));
  function nodes(root, fn) {
    if (root.nodeType === 3) { if (!off(root)) fn(root); return; }
    if (root.nodeType !== 1 || root.closest('[data-noi18n],script,style')) return;
    fn(root);
    const tw = document.createTreeWalker(root, NodeFilter.SHOW_ELEMENT | NodeFilter.SHOW_TEXT,
      { acceptNode: n => skip(n) ? NodeFilter.FILTER_REJECT : NodeFilter.FILTER_ACCEPT });
    for (let n = tw.nextNode(); n; n = tw.nextNode()) if (n.nodeType === 1 || !off(n)) fn(n); // text typed by the user (textarea) stays as is
  }
  const translate = root => nodes(root, n => n.nodeType === 3 ? trText(n) : trAttrs(n));
  const restore = root => nodes(root, n => {
    const d = done.get(n); if (!d) return;
    if (n.nodeType === 3) { if (n.nodeValue === d[1]) n.nodeValue = d[0]; }
    else for (const a in d) if (n.getAttribute(a) === d[a][1]) n.setAttribute(a, d[a][0]);
    done.delete(n);
  });
  const mo = new MutationObserver(list => {
    if (lang !== 'en') return;
    for (const m of list) {
      if (m.type === 'childList') m.addedNodes.forEach(translate);
      else if (m.type === 'characterData') { if (!off(m.target)) trText(m.target); }
      else if (m.type === 'attributes') trAttrs(m.target);
    }
  });
  const jaTitle = document.title;
  function apply() {
    document.documentElement.lang = lang;
    document.title = lang === 'en' ? (look(norm(jaTitle)) || jaTitle) : jaTitle;
    if (lang === 'en') translate(document.body); else restore(document.body);
  }
  function start() {
    apply();
    mo.observe(document.body, { childList: true, subtree: true, characterData: true, attributes: true, attributeFilter: ATTRS });
  }
  function setLang(l) {
    if (l === lang || (l !== 'ja' && l !== 'en')) return;
    lang = l;
    try { localStorage.setItem('kumitate.lang', l); } catch (e) {}
    apply(); listeners.forEach(f => f(l));
  }
  return { TR, tr, start, setLang, translate, onChange: f => listeners.push(f), missing, get lang() { return lang; }, has: k => D.has(norm(k)) };
})();
const TR = I18N.TR;
