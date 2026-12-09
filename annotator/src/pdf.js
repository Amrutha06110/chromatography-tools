/* ==== HPLC.pdf ===========================================================
 * scene -> vector PDF bytes. A small hand-written PDF 1.4 writer: paths stay
 * paths, text stays text in the standard-14 Helvetica / Times fonts
 * (WinAnsiEncoding, not embedded), alpha via ExtGState, rectangle clips,
 * provenance in the Info dictionary. No raster content, no dependencies.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "pdf", ["fonts"], function (fonts) {
  "use strict";

  const FONTS = { "sans:normal": ["F1", "Helvetica"], "sans:bold": ["F2", "Helvetica-Bold"], "serif:normal": ["F3", "Times-Roman"], "serif:bold": ["F4", "Times-Bold"] };

  function n(v) {
    if (!isFinite(v)) return "0";
    let s = (Math.round(v * 1000) / 1000).toFixed(3);
    s = s.replace(/\.?0+$/, "");
    return s === "-0" ? "0" : s;
  }
  function rgb(hex) {
    let h = String(hex || "#000").replace("#", "");
    if (h.length === 3) h = h.split("").map(function (c) { return c + c; }).join("");
    const v = parseInt(h.slice(0, 6), 16);
    return [((v >> 16) & 255) / 255, ((v >> 8) & 255) / 255, (v & 255) / 255].map(function (c) { return n(c); }).join(" ");
  }
  // PDF literal string in WinAnsi bytes; escape specials, octal for >127.
  function pdfString(text) {
    let s = "(";
    for (const ch of String(text)) {
      const c = fonts.code(ch);
      if (c === 40 || c === 41 || c === 92) s += "\\" + String.fromCharCode(c);
      else if (c < 32 || c > 126) s += "\\" + c.toString(8).padStart(3, "0");
      else s += String.fromCharCode(c);
    }
    return s + ")";
  }
  // Info strings: UTF-16BE hex with BOM.
  function infoString(text) {
    let h = "<FEFF";
    for (const ch of String(text)) {
      const cp = ch.codePointAt(0);
      if (cp > 0xffff) {
        const v = cp - 0x10000;
        h += (0xd800 + (v >> 10)).toString(16).padStart(4, "0") + (0xdc00 + (v & 0x3ff)).toString(16).padStart(4, "0");
      } else h += cp.toString(16).padStart(4, "0");
    }
    return h.toUpperCase() + ">";
  }
  function pdfDate(d) {
    const p = function (x) { return String(x).padStart(2, "0"); };
    return "D:" + d.getFullYear() + p(d.getMonth() + 1) + p(d.getDate()) + p(d.getHours()) + p(d.getMinutes()) + p(d.getSeconds());
  }

  /** opts: {title, subject, keywords, provenanceJSON, date: Date} */
  function toPDF(scene, opts) {
    opts = opts || {};
    const W = scene.width, H = scene.height;
    const gs = {};
    let gsN = 0;
    const usedFonts = {};
    const c = [];
    c.push("1 0 0 -1 0 " + n(H) + " cm");
    c.push("1 j");
    function alpha(a) {
      const k = n(a);
      if (!gs[k]) gs[k] = "GS" + gsN++;
      return "/" + gs[k] + " gs";
    }
    function emit(it) {
      if (it.type === "group") {
        c.push("q");
        if (it.clip) c.push(n(it.clip.x) + " " + n(it.clip.y) + " " + n(it.clip.w) + " " + n(it.clip.h) + " re W n");
        for (const ch of it.items) emit(ch);
        c.push("Q");
      } else if (it.type === "rect") {
        const ops = [];
        if (it.fill) ops.push(rgb(it.fill) + " rg");
        if (it.fill && it.fillOpacity != null && it.fillOpacity < 1) ops.push(alpha(it.fillOpacity));
        if (it.stroke && it.strokeWidth) ops.push(rgb(it.stroke) + " RG " + n(it.strokeWidth) + " w [] 0 d");
        ops.push(n(it.x) + " " + n(it.y) + " " + n(it.w) + " " + n(it.h) + " re");
        ops.push(it.fill && it.stroke && it.strokeWidth ? "B" : it.fill ? "f" : "S");
        c.push("q " + ops.join(" ") + " Q");
      } else if (it.type === "path") {
        const p = it.pts;
        if (!p || p.length < 4) return;
        const hasStroke = it.stroke && it.strokeWidth !== 0;
        if (!it.fill && !hasStroke) return;
        const head = ["q"];
        if (it.fill) head.push(rgb(it.fill) + " rg");
        if (it.fill && it.fillOpacity != null && it.fillOpacity < 1) head.push(alpha(it.fillOpacity));
        if (hasStroke) {
          head.push(rgb(it.stroke) + " RG " + n(it.strokeWidth || 1) + " w");
          head.push(it.dash && it.dash.length ? "[" + it.dash.map(n).join(" ") + "] 0 d" : "[] 0 d");
          head.push(it.cap === "square" ? "2 J" : it.cap === "round" ? "1 J" : "0 J");
          head.push(it.join === "miter" ? "0 j" : "1 j");
        }
        c.push(head.join(" "));
        const seg = [n(p[0]) + " " + n(p[1]) + " m"];
        for (let i = 2; i < p.length; i += 2) seg.push(n(p[i]) + " " + n(p[i + 1]) + " l");
        c.push(seg.join("\n"));
        c.push((it.closed ? "h " : "") + (it.fill && hasStroke ? "B" : it.fill ? "f" : "S") + " Q");
      } else if (it.type === "text") {
        const key = (it.font === "serif" ? "serif" : "sans") + ":" + (it.weight === "bold" ? "bold" : "normal");
        const F = FONTS[key];
        usedFonts[F[0]] = F[1];
        const w = fonts.measure(it.text, it.size, it.font, it.weight);
        const dx = it.anchor === "middle" ? -w / 2 : it.anchor === "end" ? -w : 0;
        const th = (it.rotate || 0) * Math.PI / 180;
        const cs = Math.cos(th), sn = Math.sin(th);
        const x = it.x + cs * dx, y = it.y + sn * dx;
        c.push("BT /" + F[0] + " " + n(it.size) + " Tf " + rgb(it.fill || "#000") + " rg " + [cs, sn, sn, -cs].map(n).join(" ") + " " + n(x) + " " + n(y) + " Tm " + pdfString(it.text) + " Tj ET");
      }
    }
    if (scene.background) c.push("q " + rgb(scene.background) + " rg 0 0 " + n(W) + " " + n(H) + " re f Q");
    for (const it of scene.items) {
      if (it.type === "rect" && it.x === 0 && it.y === 0 && it.w === W && it.h === H && it.fill === scene.background) continue;
      emit(it);
    }
    const content = c.join("\n") + "\n";

    // ---- objects
    const objs = [];
    const add = function (body) { objs.push(body); return objs.length; };
    const catalog = add(null), pages = add(null), page = add(null);
    const contentObj = add("<< /Length " + content.length + " >>\nstream\n" + content + "endstream");
    const fontRefs = [];
    for (const k of Object.keys(FONTS)) {
      const F = FONTS[k];
      if (!usedFonts[F[0]]) continue;
      fontRefs.push("/" + F[0] + " " + add("<< /Type /Font /Subtype /Type1 /BaseFont /" + F[1] + " /Encoding /WinAnsiEncoding >>") + " 0 R");
    }
    const gsEntries = Object.keys(gs).map(function (a) { return "/" + gs[a] + " << /Type /ExtGState /ca " + a + " /CA " + a + " >>"; });
    const date = pdfDate(opts.date || new Date());
    const info = add("<< /Title " + infoString(opts.title || "Chromatogram") +
      " /Subject " + infoString(opts.subject || "") +
      " /Keywords " + infoString(opts.keywords || "HPLC; chromatogram") +
      " /Creator " + infoString(opts.creator || "HPLC Chromatogram Annotator") +
      " /Producer " + infoString("HPLC Chromatogram Annotator PDF writer") +
      " /CreationDate (" + date + ")" +
      (opts.provenanceJSON ? " /HPLCProvenance " + infoString(opts.provenanceJSON) : "") + " >>");
    objs[catalog - 1] = "<< /Type /Catalog /Pages " + pages + " 0 R >>";
    objs[pages - 1] = "<< /Type /Pages /Kids [" + page + " 0 R] /Count 1 >>";
    objs[page - 1] = "<< /Type /Page /Parent " + pages + " 0 R /MediaBox [0 0 " + n(W) + " " + n(H) + "] /Contents " + contentObj + " 0 R /Resources << /Font << " + fontRefs.join(" ") + " >> /ExtGState << " + gsEntries.join(" ") + " >> /ProcSet [/PDF /Text] >> >>";

    let out = "%PDF-1.4\n%âãÏÓ\n";
    const offsets = [];
    objs.forEach(function (body, i) {
      offsets.push(out.length);
      out += (i + 1) + " 0 obj\n" + body + "\nendobj\n";
    });
    const xref = out.length;
    out += "xref\n0 " + (objs.length + 1) + "\n0000000000 65535 f \n";
    for (const o of offsets) out += String(o).padStart(10, "0") + " 00000 n \n";
    out += "trailer\n<< /Size " + (objs.length + 1) + " /Root " + catalog + " 0 R /Info " + info + " 0 R >>\nstartxref\n" + xref + "\n%%EOF\n";
    const bytes = new Uint8Array(out.length);
    for (let i = 0; i < out.length; i++) bytes[i] = out.charCodeAt(i) & 255;
    return bytes;
  }

  return { toPDF: toPDF, pdfString: pdfString };
});
