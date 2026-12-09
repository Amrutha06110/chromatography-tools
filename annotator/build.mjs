// Build annotator/annotator.html: inline src/*.js, src/app.css and the example
// CSVs into src/index.html. No dependencies. Usage: node annotator/build.mjs
import { readFileSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const src = join(here, "src");
let html = readFileSync(join(src, "index.html"), "utf8");
html = html.replace(/\/\*INLINE:([\w.]+)\*\//g, (_, f) => {
  const body = readFileSync(join(src, f), "utf8");
  if (/<\/script/i.test(body)) throw new Error(f + " contains </script");
  return body;
});
html = html.replace(/\/\*INLINE_TEXT:([^*]+)\*\//g, (_, f) => {
  const body = readFileSync(resolve(src, f), "utf8").trim();
  if (/[<&]/.test(body)) throw new Error(f + " has markup characters");
  return body;
});
const out = join(here, "annotator.html");
writeFileSync(out, html);
console.log("wrote", out, (html.length / 1024).toFixed(0) + " KB");
