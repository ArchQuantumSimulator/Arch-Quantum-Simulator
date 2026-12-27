// Rebuild the single-file offline edition with plain Node. No npm packages.
"use strict";
require("./build-prototype.cjs");
const fs = require("node:fs");
const path = require("node:path");
const read = name => fs.readFileSync(path.join(__dirname, name), "utf8");
const embed = (name, mime) => "data:" + mime + ";base64," +
  fs.readFileSync(path.join(__dirname, name)).toString("base64");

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
    return files.map(([, name]) => {
      const source = read(name).replace(/<\/script/gi, "<\\/script");
      return "<script>\n// " + name + "\n" + source + "\n</script>";
    }).join("\n") + "\n</body>";
  });
const dest = path.join(__dirname, "Arch.html");
fs.writeFileSync(dest, html);
console.log(`Built ${dest} (${Buffer.byteLength(html)} bytes)`);
