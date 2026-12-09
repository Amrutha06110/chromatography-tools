/* ==== HPLC.raster ========================================================
 * Raster encoders, DOM-free: baseline TIFF (8-bit RGB/RGBA, uncompressed or
 * PackBits, X/YResolution + ResolutionUnit + ImageDescription) and PNG
 * metadata injection (pHYs, tEXt/iTXt) into a PNG made by canvas.toBlob.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "raster", [], function () {
  "use strict";

  /** Pixel size for a physical length: round(mm / 25.4 * dpi). */
  function pixels(mm, dpi) { return Math.max(1, Math.round(mm / 25.4 * dpi)); }

  // ------------------------------------------------------------- CRC32
  const CRC = new Uint32Array(256);
  for (let i = 0; i < 256; i++) { let c = i; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; CRC[i] = c >>> 0; }
  function crc32(bytes, start, end) {
    let c = 0xffffffff;
    for (let i = start; i < end; i++) c = CRC[(c ^ bytes[i]) & 255] ^ (c >>> 8);
    return (c ^ 0xffffffff) >>> 0;
  }

  function ascii(s) {
    // 7-bit ASCII with \uXXXX escapes (TIFF ASCII fields, PNG tEXt keys).
    return String(s).replace(/[^\x09\x0a\x0d\x20-\x7e]/g, function (ch) { return "\\u" + ch.charCodeAt(0).toString(16).padStart(4, "0"); });
  }

  // ------------------------------------------------------------- PNG
  function chunk(type, data) {
    const out = new Uint8Array(12 + data.length);
    const dv = new DataView(out.buffer);
    dv.setUint32(0, data.length);
    for (let i = 0; i < 4; i++) out[4 + i] = type.charCodeAt(i);
    out.set(data, 8);
    dv.setUint32(8 + data.length, crc32(out, 4, 8 + data.length));
    return out;
  }
  function latin1(s) { const b = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) b[i] = s.charCodeAt(i) & 255; return b; }

  /**
   * Insert pHYs (dpi) and text chunks after IHDR, replacing any pHYs.
   * text: {Key: value}; values go in iTXt (UTF-8) so provenance keeps µ etc.
   */
  function pngWithMeta(png, dpi, text) {
    const b = png instanceof Uint8Array ? png : new Uint8Array(png);
    const dv = new DataView(b.buffer, b.byteOffset, b.byteLength);
    const parts = [b.subarray(0, 8)];
    let off = 8;
    while (off < b.length) {
      const len = dv.getUint32(off);
      const type = String.fromCharCode(b[off + 4], b[off + 5], b[off + 6], b[off + 7]);
      const end = off + 12 + len;
      if (type !== "pHYs") parts.push(b.subarray(off, end));
      if (type === "IHDR") {
        const ppm = Math.round(dpi / 0.0254);
        const ph = new Uint8Array(9);
        const pdv = new DataView(ph.buffer);
        pdv.setUint32(0, ppm); pdv.setUint32(4, ppm); ph[8] = 1;
        parts.push(chunk("pHYs", ph));
        for (const k of Object.keys(text || {})) {
          const kb = latin1(k), vb = new TextEncoder().encode(String(text[k]));
          const data = new Uint8Array(kb.length + 5 + vb.length);
          data.set(kb, 0); // keyword\0 compression-flag(0) method(0) lang\0 translated\0 text
          data.set(vb, kb.length + 5);
          parts.push(chunk("iTXt", data));
        }
      }
      off = end;
    }
    let total = 0;
    for (const p of parts) total += p.length;
    const out = new Uint8Array(total);
    let o = 0;
    for (const p of parts) { out.set(p, o); o += p.length; }
    return out;
  }

  // ------------------------------------------------------------- TIFF
  function packbitsRow(src, start, len, out) {
    let i = 0;
    while (i < len) {
      let run = 1;
      while (i + run < len && run < 128 && src[start + i + run] === src[start + i]) run++;
      if (run >= 2) { out.push(257 - run, src[start + i]); i += run; continue; }
      let lit = 1;
      while (i + lit < len && lit < 128 && !(i + lit + 1 < len && src[start + i + lit] === src[start + i + lit + 1])) lit++;
      out.push(lit - 1);
      for (let k = 0; k < lit; k++) out.push(src[start + i + k]);
      i += lit;
    }
  }

  function rational(v) {
    if (Number.isInteger(v)) return [v, 1];
    return [Math.round(v * 1000), 1000];
  }

  /**
   * Encode a baseline TIFF from RGBA pixels (Uint8ClampedArray, width*height*4).
   * opts: {dpi, description, software, datetime, alpha: bool, compression: "none"|"packbits"}
   */
  function encodeTIFF(width, height, rgba, opts) {
    opts = opts || {};
    const spp = opts.alpha ? 4 : 3;
    const rowLen = width * spp;
    // pixel data
    let strip;
    if (opts.compression === "packbits") {
      const out = [];
      const row = new Uint8Array(rowLen);
      for (let y = 0; y < height; y++) {
        for (let x = 0; x < width; x++) for (let c = 0; c < spp; c++) row[x * spp + c] = rgba[(y * width + x) * 4 + c];
        packbitsRow(row, 0, rowLen, out);
      }
      strip = Uint8Array.from(out);
    } else {
      strip = new Uint8Array(rowLen * height);
      if (spp === 4) strip.set(rgba.subarray ? rgba.subarray(0, strip.length) : rgba);
      else for (let i = 0, j = 0; i < width * height; i++) { strip[j++] = rgba[i * 4]; strip[j++] = rgba[i * 4 + 1]; strip[j++] = rgba[i * 4 + 2]; }
    }
    const desc = ascii(opts.description || "") + "\0";
    const soft = ascii(opts.software || "HPLC Chromatogram Annotator") + "\0";
    const dt = opts.datetime ? ascii(opts.datetime) + "\0" : null;
    const res = rational(opts.dpi || 300);
    const tags = [
      [256, 4, 1, width], [257, 4, 1, height], [258, 3, spp, null], [259, 3, 1, opts.compression === "packbits" ? 32773 : 1],
      [262, 3, 1, 2], [270, 2, desc.length, null], [273, 4, 1, null], [277, 3, 1, spp], [278, 4, 1, height],
      [279, 4, 1, strip.length], [282, 5, 1, null], [283, 5, 1, null], [284, 3, 1, 1], [296, 3, 1, 2], [305, 2, soft.length, null],
    ];
    if (dt) tags.push([306, 2, dt.length, null]);
    if (spp === 4) tags.push([338, 3, 1, 2]);
    tags.sort(function (a, b) { return a[0] - b[0]; });
    const ifdOff = 8;
    const ifdSize = 2 + tags.length * 12 + 4;
    let extra = ifdOff + ifdSize;
    const blobs = [];
    function place(bytes) { const o = extra; blobs.push([o, bytes]); extra += bytes.length + (bytes.length & 1); return o; }
    const bps = new Uint8Array(spp * 2); for (let i = 0; i < spp; i++) bps[i * 2] = 8;
    const ratB = function (r) { const b = new Uint8Array(8); const d = new DataView(b.buffer); d.setUint32(0, r[0], true); d.setUint32(4, r[1], true); return b; };
    const offs = {
      258: place(bps), 270: desc.length > 4 ? place(latin1(desc)) : null, 282: place(ratB(res)), 283: place(ratB(res)),
      305: place(latin1(soft)), 306: dt ? place(latin1(dt)) : null,
    };
    const stripOff = extra;
    const total = stripOff + strip.length;
    const buf = new Uint8Array(total);
    const dv = new DataView(buf.buffer);
    buf[0] = 0x49; buf[1] = 0x49; dv.setUint16(2, 42, true); dv.setUint32(4, ifdOff, true);
    dv.setUint16(ifdOff, tags.length, true);
    tags.forEach(function (t, i) {
      const p = ifdOff + 2 + i * 12;
      dv.setUint16(p, t[0], true); dv.setUint16(p + 2, t[1], true); dv.setUint32(p + 4, t[2], true);
      let v = t[3];
      if (t[0] === 273) v = stripOff;
      if (v == null) v = offs[t[0]];
      if (t[1] === 3 && t[2] === 1) dv.setUint16(p + 8, v, true);
      else if (t[0] === 270 && desc.length <= 4) { const b = latin1(desc); buf.set(b, p + 8); }
      else dv.setUint32(p + 8, v, true);
    });
    dv.setUint32(ifdOff + 2 + tags.length * 12, 0, true);
    for (const b of blobs) buf.set(b[1], b[0]);
    buf.set(strip, stripOff);
    return buf;
  }

  /** Minimal TIFF reader for tests: returns {width, height, tags}. */
  function readTIFF(bytes) {
    const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const le = bytes[0] === 0x49;
    const ifd = dv.getUint32(4, le);
    const nTags = dv.getUint16(ifd, le);
    const tags = {};
    for (let i = 0; i < nTags; i++) {
      const p = ifd + 2 + i * 12;
      const tag = dv.getUint16(p, le), type = dv.getUint16(p + 2, le), count = dv.getUint32(p + 4, le);
      let v;
      if (type === 3 && count === 1) v = dv.getUint16(p + 8, le);
      else if (type === 4 && count === 1) v = dv.getUint32(p + 8, le);
      else if (type === 5) { const o = dv.getUint32(p + 8, le); v = dv.getUint32(o, le) / dv.getUint32(o + 4, le); }
      else if (type === 2) { const o = count > 4 ? dv.getUint32(p + 8, le) : p + 8; v = String.fromCharCode.apply(null, bytes.subarray(o, o + count - 1)); }
      else v = dv.getUint32(p + 8, le);
      tags[tag] = v;
    }
    return { width: tags[256], height: tags[257], tags: tags };
  }

  return { pixels: pixels, crc32: crc32, pngWithMeta: pngWithMeta, encodeTIFF: encodeTIFF, readTIFF: readTIFF, ascii: ascii };
});
