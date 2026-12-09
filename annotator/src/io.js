/* ==== HPLC.io ============================================================
 * CSV parsing (superset of the Streamlit reader), DAD1A / AB-number
 * conventions, and SHA-256 for dataset identity. DOM-free.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "io", [], function () {
  "use strict";

  // ------------------------------------------------------------- decoding
  function decodeBytes(bytes) {
    const b = bytes instanceof Uint8Array ? bytes : new Uint8Array(bytes);
    if (b.length >= 2 && b[0] === 0xff && b[1] === 0xfe) return new TextDecoder("utf-16le").decode(b.subarray(2));
    if (b.length >= 2 && b[0] === 0xfe && b[1] === 0xff) return new TextDecoder("utf-16be").decode(b.subarray(2));
    if (b.length >= 3 && b[0] === 0xef && b[1] === 0xbb && b[2] === 0xbf) return new TextDecoder("utf-8").decode(b.subarray(3));
    // BOM-less UTF-16 (Agilent exports sometimes): many NULs in odd bytes.
    let z = 0;
    const m = Math.min(b.length, 400);
    for (let i = 1; i < m; i += 2) if (b[i] === 0) z++;
    if (m > 8 && z > m / 4) return new TextDecoder("utf-16le").decode(b);
    return new TextDecoder("utf-8").decode(b);
  }

  // ------------------------------------------------------------- parsing
  const NUM = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/;
  function toNumber(s, decimalComma) {
    if (s == null) return NaN;
    let t = s.trim();
    if (t.length >= 2 && (t[0] === '"' || t[0] === "'") && t[t.length - 1] === t[0]) t = t.slice(1, -1).trim();
    if (decimalComma) t = t.replace(",", ".");
    return NUM.test(t) ? Number(t) : NaN;
  }

  function detectDelimiter(lines) {
    const cands = [",", ";", "\t"];
    const sample = lines.filter(function (l) { return l.trim() !== ""; }).slice(0, 50);
    let best = null, bestScore = 0;
    for (const c of cands) {
      let score = 0;
      for (const l of sample) if (l.indexOf(c) >= 0) score++;
      if (score > bestScore) { best = c; bestScore = score; }
    }
    return best || "whitespace";
  }

  /**
   * Parse a time/intensity CSV.
   * Superset of app.read_two_col_csv: first two columns, numeric coercion,
   * rows with a non-numeric value dropped (header lines included).
   * Returns {time, intensity, delimiter, header, dropped, sorted, notices}.
   */
  function parseCSV(text) {
    const lines = text.split(/\r\n|\n|\r/);
    const delimiter = detectDelimiter(lines);
    const split = delimiter === "whitespace"
      ? function (l) { return l.trim().split(/\s+/); }
      : function (l) { return l.split(delimiter); };
    // Decimal comma: ';' or tab delimited and numbers like 1,23 without '.'
    let decimalComma = false;
    if (delimiter !== ",") {
      const probe = lines.slice(0, 50).join("\n");
      decimalComma = /\d,\d/.test(probe) && !/\d\.\d/.test(probe);
    }
    const t = [], y = [];
    let dropped = 0, header = null, seenData = false;
    for (const line of lines) {
      if (line.trim() === "") continue;
      const f = split(line);
      const a = toNumber(f[0], decimalComma), b = toNumber(f[1], decimalComma);
      if (a === a && b === b && f.length >= 2) {
        t.push(a); y.push(b); seenData = true;
      } else {
        dropped++;
        if (!seenData && header === null) header = f.slice(0, 2).map(function (s) { return s.trim(); });
      }
    }
    const notices = [];
    let time = Float64Array.from(t), intensity = Float64Array.from(y);
    let sorted = false;
    for (let i = 1; i < time.length; i++) {
      if (!(time[i] > time[i - 1])) {
        if (time[i] < time[i - 1]) sorted = true;
      }
    }
    if (sorted) {
      const idx = Array.from(time, function (_, i) { return i; });
      idx.sort(function (a, b) { return time[a] - time[b] || a - b; });
      time = Float64Array.from(idx, function (i) { return t[i]; });
      intensity = Float64Array.from(idx, function (i) { return y[i]; });
      notices.push("Time values were not in increasing order; rows were sorted by time.");
    }
    if (dropped) notices.push(dropped + " non-numeric row(s) skipped" + (header ? " (header: " + header.join(", ") + ")" : "") + ".");
    return { time: time, intensity: intensity, delimiter: delimiter, decimalComma: decimalComma, header: header, dropped: dropped, sorted: sorted, notices: notices };
  }

  // ------------------------------------------------- DAD1A / AB conventions
  const AB_RE = /(?<![A-Za-z])(AB[\s\-_]?\d+)/i;

  /** First AB<digits> in any source string, normalised (AB-734 -> AB734). */
  function extractAB() {
    for (let i = 0; i < arguments.length; i++) {
      const m = AB_RE.exec(String(arguments[i]));
      if (m) return m[1].replace(/[\s\-_]/g, "").toUpperCase();
    }
    return null;
  }

  function basename(p) { const s = String(p).split(/[\\/]/); return s[s.length - 1]; }
  function stem(p) { const b = basename(p); const i = b.lastIndexOf("."); return i > 0 ? b.slice(0, i) : b; }
  function ext(p) { const b = basename(p); const i = b.lastIndexOf("."); return i > 0 ? b.slice(i).toLowerCase() : ""; }

  function isDAD1A(path) {
    return stem(path).toUpperCase().indexOf("DAD1A") >= 0 && ext(path) === ".csv";
  }

  /**
   * Label for a file from its relative path ("Folder/sub/x_DAD1A.csv"):
   * AB number from the nearest ancestor folder that has one, else the
   * parent folder name, else the file stem.
   */
  function labelFor(relPath) {
    const parts = String(relPath).split(/[\\/]/).filter(Boolean);
    const dirs = parts.slice(0, -1);
    for (let i = dirs.length - 1; i >= 0; i--) {
      const ab = extractAB(dirs[i]);
      if (ab) return ab;
    }
    if (dirs.length) return dirs[dirs.length - 1];
    return stem(parts[parts.length - 1] || relPath);
  }

  /**
   * Pick the files to load from a folder selection: DAD1A CSVs if any,
   * otherwise every .csv. files: [{path}] -> sorted [{path, label}].
   */
  function selectFolderFiles(files) {
    const csv = files.filter(function (f) { return ext(f.path) === ".csv"; });
    const dad = csv.filter(function (f) { return isDAD1A(f.path); });
    const chosen = (dad.length ? dad : csv).slice().sort(function (a, b) { return a.path < b.path ? -1 : a.path > b.path ? 1 : 0; });
    return { files: chosen.map(function (f) { return Object.assign({}, f, { label: labelFor(f.path) }); }), dad1aOnly: dad.length > 0 };
  }

  // --------------------------------------------------------------- sha256
  const K = new Uint32Array([
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2]);

  function sha256(input) {
    const msg = typeof input === "string" ? new TextEncoder().encode(input) : (input instanceof Uint8Array ? input : new Uint8Array(input));
    const len = msg.length;
    const total = ((len + 9 + 63) >> 6) << 6;
    const buf = new Uint8Array(total);
    buf.set(msg);
    buf[len] = 0x80;
    const dv = new DataView(buf.buffer);
    dv.setUint32(total - 8, Math.floor(len / 0x20000000));
    dv.setUint32(total - 4, (len << 3) >>> 0);
    const H = new Uint32Array([0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19]);
    const W = new Uint32Array(64);
    for (let off = 0; off < total; off += 64) {
      for (let i = 0; i < 16; i++) W[i] = dv.getUint32(off + i * 4);
      for (let i = 16; i < 64; i++) {
        const a = W[i - 15], b = W[i - 2];
        const s0 = ((a >>> 7) | (a << 25)) ^ ((a >>> 18) | (a << 14)) ^ (a >>> 3);
        const s1 = ((b >>> 17) | (b << 15)) ^ ((b >>> 19) | (b << 13)) ^ (b >>> 10);
        W[i] = (W[i - 16] + s0 + W[i - 7] + s1) >>> 0;
      }
      let a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
      for (let i = 0; i < 64; i++) {
        const S1 = ((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7));
        const ch = (e & f) ^ (~e & g);
        const t1 = (h + S1 + ch + K[i] + W[i]) >>> 0;
        const S0 = ((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10));
        const mj = (a & b) ^ (a & c) ^ (b & c);
        const t2 = (S0 + mj) >>> 0;
        h = g; g = f; f = e; e = (d + t1) >>> 0; d = c; c = b; b = a; a = (t1 + t2) >>> 0;
      }
      H[0] += a; H[1] += b; H[2] += c; H[3] += d; H[4] += e; H[5] += f; H[6] += g; H[7] += h;
    }
    let out = "";
    for (let i = 0; i < 8; i++) out += H[i].toString(16).padStart(8, "0");
    return out;
  }

  return {
    decodeBytes: decodeBytes,
    parseCSV: parseCSV,
    toNumber: toNumber,
    extractAB: extractAB,
    labelFor: labelFor,
    isDAD1A: isDAD1A,
    selectFolderFiles: selectFolderFiles,
    basename: basename,
    stem: stem,
    sha256: sha256,
  };
});
