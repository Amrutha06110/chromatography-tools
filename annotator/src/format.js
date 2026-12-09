/* ==== HPLC.format ========================================================
 * Python-compatible number formatting ({x:.2f}, {x:.1f}%, {x:.3g}, {x:.2e})
 * and peak-label templates. Every number printed anywhere (figure, table,
 * CSV, metadata) goes through here, so they cannot disagree. DOM-free.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "format", [], function () {
  "use strict";

  // Exact decimal digits of a double (toFixed is exact for |x| < 1e21).
  // Round to `d` decimals with ties-to-even, like Python's format().
  function fixed(x, d) {
    if (!isFinite(x)) return x !== x ? "nan" : (x > 0 ? "inf" : "-inf");
    if (Math.abs(x) >= 1e21) return x.toFixed(d);
    const neg = x < 0 || Object.is(x, -0);
    const ax = Math.abs(x);
    const extra = Math.min(100, d + 60);
    const s = ax.toFixed(extra);
    const dot = s.indexOf(".");
    const tail = s.slice(dot + 1 + d);
    let r;
    if (/^50*$/.test(tail)) {
      // Exact tie: round half to even.
      const kept = s.slice(0, dot + 1 + d).replace(/\.$/, "");
      const lastDigit = Number(kept.replace(".", "").slice(-1));
      r = lastDigit % 2 === 0 ? kept : ax.toFixed(d);
      if (d === 0 && r.endsWith(".")) r = r.slice(0, -1);
    } else {
      r = ax.toFixed(d);
    }
    return (neg ? "-" : "") + r;
  }

  function expo(x, d) {
    if (!isFinite(x)) return fixed(x, d);
    if (x === 0) return (Object.is(x, -0) ? "-" : "") + (0).toFixed(d) + "e+00";
    // toExponential rounds the exact binary value (ties away from zero,
    // which only differs from Python on exactly representable ties).
    const parts = x.toExponential(d).split("e");
    const m = parts[0];
    const e = Number(parts[1]);
    const es = (e < 0 ? "-" : "+") + String(Math.abs(e)).padStart(2, "0");
    return m + "e" + es;
  }

  function general(x, p) {
    if (p === 0) p = 1;
    if (!isFinite(x)) return fixed(x, 0);
    if (x === 0) return Object.is(x, -0) ? "-0" : "0";
    const te = x.toExponential(p - 1);
    const e = Number(te.split("e")[1]);
    let s;
    if (e >= -4 && e < p) {
      s = fixed(x, p - 1 - e);
      if (s.indexOf(".") >= 0) s = s.replace(/0+$/, "").replace(/\.$/, "");
    } else {
      s = expo(x, p - 1);
      const parts = s.split("e");
      let m = parts[0];
      if (m.indexOf(".") >= 0) m = m.replace(/0+$/, "").replace(/\.$/, "");
      s = m + "e" + parts[1];
    }
    return s;
  }

  /** Python repr() of a float, for unformatted fields. */
  function repr(x) {
    if (typeof x !== "number") return String(x);
    if (!isFinite(x)) return x !== x ? "nan" : (x > 0 ? "inf" : "-inf");
    if (Number.isInteger(x) && Math.abs(x) < 1e16) return x.toFixed(1);
    let s = String(x);
    s = s.replace(/e([+-])(\d)$/, "e$10$2");
    return s;
  }

  /** Python format(x, spec) for specs [,][.N](f|e|g|%|d). */
  function pyFormat(x, spec) {
    if (x == null) return "";
    if (typeof x !== "number") return String(x);
    if (!spec) return repr(x);
    const m = /^(,)?(?:\.(\d+))?([fFeEgGd%])?$/.exec(spec);
    if (!m) return repr(x);
    const comma = !!m[1];
    const prec = m[2] != null ? Number(m[2]) : 6;
    const type = m[3] || "g";
    let s;
    switch (type) {
      case "f": case "F": s = fixed(x, prec); break;
      case "e": case "E": s = expo(x, prec); if (type === "E") s = s.toUpperCase(); break;
      case "g": case "G": s = m[2] == null && !m[3] ? repr(x) : general(x, prec); break;
      case "%": s = fixed(x * 100, prec) + "%"; break;
      case "d": s = fixed(Math.round(x), 0); break;
      default: s = repr(x);
    }
    if (comma) {
      const parts = s.split(".");
      parts[0] = parts[0].replace(/\B(?=(\d{3})+(?!\d))/g, ",");
      s = parts.join(".");
    }
    return s;
  }

  const FIELDS = ["rt", "area_pct", "area", "height", "start", "end", "name", "trace", "id", "baseline", "n"];

  /** Values a label template can use, from a Peak object. */
  function peakFields(pk) {
    return {
      rt: pk.time, area_pct: pk.areaPct, area: pk.area, height: pk.height,
      start: pk.startTime, end: pk.endTime, name: pk.name || "", trace: pk.traceLabel || "",
      id: pk.id, baseline: pk.baselineMethod || "none", n: pk.number,
      // MW calibration (null -> empty when not calibrated)
      mw: pk.mw == null ? null : pk.mw, mw_flag: pk.mw != null && pk.mwExtrapolated ? "*" : "", std: pk.standard || "",
    };
  }

  /**
   * Render a template like "t={rt:.2f}, {area_pct:.1f}%" ({{ and }} escape).
   * Unknown fields are left as typed so mistakes are visible.
   */
  function template(tpl, fields) {
    return String(tpl).replace(/\{\{|\}\}|\{([a-z_]+)(?::([^}]*))?\}/g, function (all, key, spec) {
      if (all === "{{") return "{";
      if (all === "}}") return "}";
      if (!(key in fields)) return all;
      const v = fields[key];
      if (v == null) return "";
      return typeof v === "number" ? pyFormat(v, spec) : String(v);
    }).trim();
  }

  /** CSV cell escaping (RFC 4180). */
  function csvCell(v) {
    if (v == null) return "";
    const s = typeof v === "number" ? repr(v) : String(v);
    return /[",\n\r]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }

  return { fixed: fixed, expo: expo, general: general, repr: repr, pyFormat: pyFormat, template: template, peakFields: peakFields, FIELDS: FIELDS, csvCell: csvCell };
});
