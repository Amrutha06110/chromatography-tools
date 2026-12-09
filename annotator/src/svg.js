/* ==== HPLC.svg ===========================================================
 * scene -> SVG string. Text stays <text> (font stack, no kerning, so widths
 * match the AFM layout); provenance goes in <metadata>. No raster content.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "svg", [], function () {
  "use strict";

  const FONT = {
    sans: "Helvetica, Arial, 'Liberation Sans', 'Nimbus Sans', sans-serif",
    serif: "'Times New Roman', Times, 'Liberation Serif', 'Nimbus Roman', serif",
  };

  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;").replace(/'/g, "&#39;");
  }
  function num(v) {
    if (!isFinite(v)) return "0";
    const s = (Math.round(v * 1000) / 1000).toString();
    return s.indexOf("e") >= 0 ? v.toFixed(3) : s;
  }

  function pathD(pts, closed) {
    if (pts.length < 2) return "";
    const parts = new Array(pts.length / 2);
    parts[0] = "M" + num(pts[0]) + " " + num(pts[1]);
    for (let i = 2, k = 1; i < pts.length; i += 2, k++) parts[k] = (k === 1 ? "L" : "") + num(pts[i]) + " " + num(pts[i + 1]);
    return parts.join(" ") + (closed ? "Z" : "");
  }

  /**
   * opts: {pxWidth, pxHeight} to size in pixels (rasterization) instead of
   * mm; {display: true} to omit the XML prolog/metadata; {title}.
   */
  function toSVG(scene, opts) {
    opts = opts || {};
    const W = scene.width, H = scene.height;
    let clipN = 0;
    const defs = [];
    const out = [];
    function emit(it) {
      if (it.type === "group") {
        let open = "<g";
        if (it.clip) {
          const id = (opts.idPrefix || "c") + clipN++;
          defs.push('<clipPath id="' + id + '"><rect x="' + num(it.clip.x) + '" y="' + num(it.clip.y) + '" width="' + num(it.clip.w) + '" height="' + num(it.clip.h) + '"/></clipPath>');
          open += ' clip-path="url(#' + id + ')"';
        }
        if (it.role && opts.display) open += ' data-role="' + esc(it.role) + '"';
        out.push(open + ">");
        for (const c of it.items) emit(c);
        out.push("</g>");
      } else if (it.type === "rect") {
        out.push('<rect x="' + num(it.x) + '" y="' + num(it.y) + '" width="' + num(it.w) + '" height="' + num(it.h) + '"' + paint(it) + "/>");
      } else if (it.type === "path") {
        if (!it.pts || it.pts.length < 4) return;
        out.push('<path d="' + pathD(it.pts, it.closed) + '"' + paint(it) + "/>");
      } else if (it.type === "text") {
        let a = '<text x="' + num(it.x) + '" y="' + num(it.y) + '" font-family="' + esc(FONT[it.font] || FONT.sans) + '" font-size="' + num(it.size) + '"';
        if (it.weight === "bold") a += ' font-weight="bold"';
        if (it.anchor && it.anchor !== "start") a += ' text-anchor="' + it.anchor + '"';
        if (it.rotate) a += ' transform="rotate(' + num(it.rotate) + " " + num(it.x) + " " + num(it.y) + ')"';
        a += ' fill="' + esc(it.fill || "#000") + '"';
        out.push(a + ">" + esc(it.text) + "</text>");
      }
    }
    function paint(it) {
      let s = "";
      s += ' fill="' + (it.fill ? esc(it.fill) : "none") + '"';
      if (it.fill && it.fillOpacity != null && it.fillOpacity < 1) s += ' fill-opacity="' + num(it.fillOpacity) + '"';
      if (it.stroke && it.strokeWidth !== 0) {
        s += ' stroke="' + esc(it.stroke) + '" stroke-width="' + num(it.strokeWidth || 1) + '"';
        if (it.dash && it.dash.length) s += ' stroke-dasharray="' + it.dash.map(num).join(" ") + '"';
        s += ' stroke-linejoin="' + (it.join || "round") + '"';
        if (it.cap) s += ' stroke-linecap="' + it.cap + '"';
      }
      return s;
    }
    for (const it of scene.items) emit(it);
    const w = opts.pxWidth ? opts.pxWidth : num(W / 72 * 25.4) + "mm";
    const h = opts.pxHeight ? opts.pxHeight : num(H / 72 * 25.4) + "mm";
    let head = "";
    if (!opts.display) head += '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n';
    head += '<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="' + w + '" height="' + h + '" viewBox="0 0 ' + num(W) + " " + num(H) + '" style="font-kerning:none;text-rendering:geometricPrecision">';
    if (!opts.display) {
      if (opts.title) head += "\n<title>" + esc(opts.title) + "</title>";
      if (scene.meta) head += '\n<metadata><hplc:provenance xmlns:hplc="urn:hplc-annotator:provenance">' + esc(JSON.stringify(scene.meta)) + "</hplc:provenance></metadata>";
    }
    return head + (defs.length ? "\n<defs>" + defs.join("") + "</defs>" : "") + "\n" + out.join("\n") + "\n</svg>\n";
  }

  return { toSVG: toSVG, FONT: FONT, esc: esc };
});
