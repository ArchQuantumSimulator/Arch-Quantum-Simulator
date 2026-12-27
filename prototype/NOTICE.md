# Offline runtime and fonts

Arch bundles Pyodide 314.0.8 (MPL 2.0) with CPython 3.14.2. The browser loads the runtime from `prototype/runtime.js`. The standalone edition embeds the same files in `Arch.html`.

- [Pyodide source](https://github.com/pyodide/pyodide/tree/314.0.8) and [MPL 2.0](MPL-2.0.txt)
- [Pyodide npm archive](https://registry.npmjs.org/pyodide/-/pyodide-314.0.8.tgz), SHA-256 `9a52704e0ae5b07aaacb8e4fed9f1658e8024694a078695ea45ac79dee4cefcb`
- [CPython source](https://github.com/python/cpython/tree/v3.14.2) and [Python license](PYTHON-LICENSE.txt)
- Adwaita Sans and Adwaita Mono are distributed under the [SIL Open Font License](../fonts/OFL.txt).

To repack the runtime from the extracted npm package, run `node build-prototype.cjs /path/to/package` followed by `node build.cjs` from the directory containing `index.html`.
