// Rebuild the single-file offline edition with plain Node. No npm packages.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const read = name => fs.readFileSync(path.join(__dirname, name), "utf8");
const embed = (name, mime) => {
  const buf = fs.readFileSync(path.join(__dirname, name));
  if (buf.subarray(0, 42).toString("utf8") === "version https://git-lfs.github.com/spec/v1") {
    throw new Error(`Refusing to inline Git LFS pointer for ${name}; fetch LFS binary first.`);
  }
  return "data:" + mime + ";base64," + buf.toString("base64");
};

const css = read("arch.css").replace(/url\("(fonts\/[^"]+\.woff2)"\)/g,
  (_, name) => 'url("' + embed(name, "font/woff2") + '")');
const html = read("index.html")
  .replace('href="logo.svg"', 'href="' + embed("logo.svg", "image/svg+xml") + '"')
  .replace('src="logo.svg"', 'src="' + embed("logo.svg", "image/svg+xml") + '"')
  .replace('<link rel="stylesheet" href="arch.css">',
    () => "<style>\n/*\n" + read("fonts/OFL.txt") + "\n*/\n" + css + "\n</style>")
  .replace(/  <script src="[^"]+" defer><\/script>\n/g, "")
  .replace("</body>", () => {
    const files = [...read("index.html").matchAll(/<script src="([^"]+)" defer>/g)];
    return files.map(([, src]) => {
      const name = src.split("?")[0]; // Browser cache versions are not part of local file names.
      const source = read(name).replace(/<\/script/gi, "<\\/script");
      return "<script>\n// " + name + "\n" + source + "\n</script>";
    }).join("\n") + "\n</body>";
  });
const dest = path.join(__dirname, "Arch.html");
fs.writeFileSync(dest, html);
console.log(`Built ${dest} (${Buffer.byteLength(html)} bytes)`);
