// The circuit graphic renders a viewport of the actual schedule. A long
// circuit can scroll without creating an SVG element for every gate.
function createCircuitViewer(element, onTip, onHide, setIcon, t) {
  "use strict";
  const get = id => document.getElementById(id);
  const viewport = get("diagramScroll"), svg = get("diagram"), space = get("diagramSpace");
  const overview = get("routeOverview"), map = get("routeMap"), canvas = map.querySelector("canvas");
  const range = get("layerRange"), windowBox = get("mapWindow");
  const dialog = get("circuitDialog"), home = element.parentElement;
  const labels = {sdg: "S†", tdg: "T†", sxdg: "SX†", cu1: "U1", crz: "RZ", cp: "P", cy: "Y"};
  const palette = {
    gate: ["var(--gate)", "var(--mint)", "var(--ink)"],
    control: ["var(--control)", "var(--cyan)", "var(--cyan)"],
    phase: ["var(--phase)", "var(--phase-edge)", "var(--phase-text)"],
    swap: ["var(--panel)", "var(--swap)", "var(--text)"],
  };
  let mode = "routed", model = null, zoom = 1, frame = 0;
  let visits = [], geometry = null;

  function recolor(name) {
    if (name.endsWith("swap")) return palette.swap;
    if (["t", "tdg", "s", "sdg", "p", "u1", "cp", "cu1", "ry", "rz", "crz", "rx", "rzz"].includes(name)) {
      return palette.phase;
    }
    if (name.startsWith("c")) return palette.control;
    return palette.gate;
  }

  function firstColumn(gates, column) {
    let lo = 0, hi = gates.length;
    while (lo < hi) {
      const mid = lo + Math.floor((hi - lo) / 2);
      if (gates[mid][0] < column) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  }

  // Store only changes of occupant in flat [layer, wire, ...] pairs per site so
  // circuits with millions of routing SWAPs never allocate millions of sub-arrays.
  function indexMoves(data) {
    const history = Array.from({length: data.stats.n}, (_, q) => [0, q]);
    for (const [layer, , [a, b], , logical] of data.routed.gates) {
      if (logical !== null) continue;
      const ha = history[a], hb = history[b];
      const x = ha[ha.length - 1], y = hb[hb.length - 1];
      ha.push(layer + 1, y);
      hb.push(layer + 1, x);
    }
    return history;
  }

  function occupant(site, layer) {
    const log = visits[site];
    let lo = 0, hi = log.length >>> 1;
    const target = layer + 1;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (log[mid * 2] < target) lo = mid + 1;
      else hi = mid;
    }
    return log[(lo - 1) * 2 + 1];
  }

  function drawOverview({left, start, top, col, row, vw, vh, ox, oy}) {
    const {depth, gates} = model.routed, n = model.stats.n;
    const x = Math.max(0, (ox + left - start) / col);
    const y = Math.max(0, (oy - top) / row);
    const end = Math.min(depth, (ox + vw - start) / col);
    const bottom = Math.min(n, (oy + vh - top) / row);
    const first = Math.floor(x) + 1, last = Math.ceil(end);
    range.textContent = t("layers", first, last);
    map.setAttribute("aria-valuetext", range.textContent);
    map.setAttribute("aria-valuenow", first);
    map.setAttribute("aria-valuemax", Math.floor((viewport.scrollWidth - vw + left - start) / col) + 1);

    // Rasterize once per circuit and size. Use direct ImageData rasterization when
    // the physical schedule contains tens of thousands or millions of routed gates.
    const w = map.clientWidth, h = map.clientHeight;
    const width = Math.round(w * devicePixelRatio), height = Math.round(h * devicePixelRatio);
    if (canvas.width !== width || canvas.height !== height) {
      canvas.width = width;
      canvas.height = height;
      const ctx = canvas.getContext("2d");
      const dx = width / depth, dy = height / n;
      if (gates.length > 25000 && width > 0 && height > 0) {
        const img = ctx.createImageData(width, height);
        const buf = img.data;
        const bw = Math.max(1, Math.floor(dx)), bh = Math.max(1, Math.floor(dy));
        for (const [layer, , sites, , logical] of gates) {
          const r = logical === null ? 0x92 : 0x48;
          const g = logical === null ? 0xbd : 0xe5;
          const b = logical === null ? 0xbd : 0xb1;
          const px0 = Math.min(width - 1, Math.max(0, Math.floor(layer * dx)));
          const px1 = Math.min(width, px0 + bw);
          for (const site of sites) {
            const py0 = Math.min(height - 1, Math.max(0, Math.floor(site * dy)));
            const py1 = Math.min(height, py0 + bh);
            for (let py = py0; py < py1; ++py) {
              let off = (py * width + px0) * 4;
              for (let px = px0; px < px1; ++px, off += 4) {
                buf[off] = r; buf[off + 1] = g; buf[off + 2] = b; buf[off + 3] = 255;
              }
            }
          }
        }
        ctx.putImageData(img, 0, 0);
      } else {
        for (const [layer, , sites, , logical] of gates) {
          ctx.fillStyle = logical === null ? "#92bdbd" : "#48e5b1";
          for (const site of sites) {
            ctx.fillRect(Math.floor(layer * dx), Math.floor(site * dy),
              Math.max(1, Math.floor(dx)), Math.max(1, Math.floor(dy)));
          }
        }
      }
    }
    const bw = Math.max(4, (end - x) / depth * w), bh = Math.max(4, (bottom - y) / n * h);
    windowBox.style.width = bw + "px";
    windowBox.style.height = bh + "px";
    windowBox.style.left = Math.min(w - bw, x / depth * w) + "px";
    windowBox.style.top = Math.min(h - bh, y / n * h) + "px";
  }

  function seek(event) {
    if (!geometry || !map.hasPointerCapture(event.pointerId)) return;
    const rect = map.getBoundingClientRect();
    const {left, start, top, col, row, vw, vh} = geometry;
    const x = (event.clientX - rect.left) / rect.width;
    const y = (event.clientY - rect.top) / rect.height;
    viewport.scrollTo(start + x * model.routed.depth * col - (left + vw) / 2,
                      top + y * model.stats.n * row - vh / 2);
  }
  map.onpointerdown = event => {
    if (event.button !== 0) return;
    map.setPointerCapture(event.pointerId);
    seek(event);
  };
  map.onpointermove = seek;
  map.onkeydown = event => {
    if (!geometry) return;
    const {col, vw, left} = geometry;
    const steps = {ArrowLeft: -col, ArrowRight: col, ArrowUp: col, ArrowDown: -col,
      PageUp: vw - left, PageDown: left - vw, Home: -viewport.scrollWidth, End: viewport.scrollWidth};
    if (Object.hasOwn(steps, event.key)) {
      event.preventDefault();
      viewport.scrollLeft += steps[event.key];
    }
  };

  function draw() {
    frame = 0;
    if (!model || !viewport.clientWidth || !viewport.clientHeight) return;
    const {depth, gates} = model[mode];
    const n = model.stats.n;
    const vw = viewport.clientWidth, vh = viewport.clientHeight;
    const compact = vw < 550;
    const left = (compact ? 48 : 98) + Math.max(0, String(n - 1).length - 2) * 8;
    const right = compact ? 18 : 32;
    const minCol = compact && depth <= 10 ? 30 : 42;
    const row = Math.max(32, Math.min(dialog.open ? 84 : 62, (vh - 28) / n)) * zoom;
    const col = Math.max(minCol, Math.min(132, (vw - left - right) / Math.max(1, depth))) * zoom;
    const width = Math.max(vw, Math.ceil(left + Math.max(1, depth) * col + right));
    const height = Math.max(vh, Math.ceil(n * row + 24));
    const start = left + (width - left - right - depth * col) / 2;
    const y0 = (height - n * row) / 2 + row / 2;
    space.style.width = width + "px";
    space.style.height = height + "px";
    const ox = viewport.scrollLeft, oy = viewport.scrollTop;
    overview.hidden = mode !== "routed" || depth < 20 || width <= vw;
    geometry = overview.hidden ? null : {left, start, top: y0 - row / 2, col, row, vw, vh, ox, oy};
    if (geometry) drawOverview(geometry);
    const entryLayer = Math.max(0, Math.round((ox + left - start) / col));
    const radius = Math.max(7, Math.min(18 * zoom, row * .36, col * .38));
    const font = Math.max(9, Math.min(15 * zoom, radius * 1.04));
    const pen = Math.min(2, Math.max(1.45, radius * .114));
    const first = Math.max(0, Math.floor((oy - y0) / row));
    const last = Math.min(n - 1, Math.ceil((oy + vh - y0) / row));
    const y = q => Math.round((y0 + q * row - oy) * 2) / 2;
    let wires = "", symbols = "", labelsSvg = "";
    const xEnd = width - right - ox;

    for (let q = first; q <= last; ++q) {
      const cy = y(q);
      wires += `<path d="M${left} ${cy}H${xEnd}" stroke="var(--wire)" stroke-width="1.2"/>`;
      if (xEnd <= vw) wires += `<circle cx="${xEnd}" cy="${cy}" r="2.7" fill="var(--endpoint)"/>`;
      const moved = mode === "routed" && entryLayer > 0;
      const logical = moved ? occupant(q, entryLayer) : q;
      labelsSvg += `<text x="${compact ? 12 : 24}" y="${cy}" fill="var(--text)" font-size="${compact ? 13 : 15}">q<tspan dy="3.5" font-size="${compact ? 10 : 12}">${logical}</tspan></text>`;
      if (!compact && moved) {
        labelsSvg += `<text x="${left - 36}" y="${cy}" font-size="12" fill="var(--medium)">s${q}</text>`;
      } else if (!compact) {
        const value = model.start[n - 1 - q];
        labelsSvg += `<text x="${left - 36}" y="${cy}" font-size="14" fill="${value === "1" ? "var(--mint)" : "var(--muted)"}">|${value}⟩</text>`;
      }
    }

    function gate(name, sites, pos, index, wrap, routing) {
      const [fill, color, fg] = name === "swap" && !routing ? palette.control : recolor(name);
      const x = Math.round(pos * 2) / 2;
      const min = Math.min(...sites), max = Math.max(...sites);
      const size = radius * 2, target = sites.at(-1);
      const parts = [];
      function line(path, stroke = color, weight = pen) {
        return `<path d="${path}" stroke="${stroke}" stroke-width="${weight}" fill="none" stroke-linecap="round"/>`;
      }
      function dot(q, r = radius * .32) {
        return `<circle cx="${x}" cy="${y(q)}" r="${r}" fill="${color}"/>`;
      }
      function cross(q, diagonal) {
        const cy = y(q), s = radius * (diagonal ? .46 : .49);
        if (diagonal) {
          return line(`M${x-s} ${cy-s}l${2*s} ${2*s}M${x+s} ${cy-s}l${-2*s} ${2*s}`, color, pen + .3);
        }
        return `<circle cx="${x}" cy="${cy}" r="${radius * .79}" stroke="${color}" fill="${fill}" stroke-width="${pen}"/>` +
          line(`M${x-s} ${cy}h${2*s}M${x} ${cy-s}v${2*s}`);
      }
      function box(q, label) {
        const cy = y(q);
        const boxWidth = Math.min(col * .88, Math.max(size, (label.length * .61 + .68) * font));
        const textSize = Math.min(font, (boxWidth - 4) / (label.length * .61));
        return `<rect x="${x-boxWidth/2}" y="${cy-radius}" width="${boxWidth}" height="${size}" rx="${radius*.36}"
           stroke="${color}" stroke-width="1.15" fill="${fill}"/>
           <text x="${x}" y="${cy + .6}" font-size="${textSize}" text-anchor="middle" fill="${fg}" stroke="${fg}" stroke-width=".55">${label}</text>`;
      }
      if (wrap) {
        // The last and first sites touch on the ring. Only the two
        // endpoints participate, even if inner sites share this layer.
        const reach = Math.min(row / 2 + 4, radius + 8 * zoom), tip = 3.5 * zoom;
        for (const q of sites) {
          const sign = q === 0 ? -1 : 1, end = y(q) + sign * reach;
          parts.push(line(`M${x} ${y(q)}V${end}m${-tip} ${-sign*tip}l${tip} ${sign*tip}l${tip} ${-sign*tip}`));
        }
      } else if (min !== max) {
        const link = `M${x} ${y(min)}V${y(max)}`;
        parts.push(line(link, "var(--canvas)", pen + 3), line(link, color));
      }
      if (name === "swap" || name === "cswap") {
        if (sites.length === 3) parts.push(dot(sites[0]));
        parts.push(cross(sites.at(-2), true), cross(target, true));
      } else if (name === "rzz") {
        for (const q of sites) parts.push(box(q, "ZZ"));
      } else {
        for (const q of sites.slice(0, -1)) parts.push(dot(q));
        if (name === "cx" || name === "ccx") parts.push(cross(target, false));
        else if (name === "cz" || name === "ccz") parts.push(dot(target));
        else parts.push(box(target, labels[name] || name.toUpperCase()));
      }
      // Only known gate names enter this SVG. Raw source and angles appear
      // via textContent in the tooltip.
      function hit(a, b) {
        return `<rect fill="transparent" x="${x-radius}" y="${y(a)-radius}"
          width="${size}" height="${y(b)-y(a)+size}"/>`;
      }
      const hits = wrap ? hit(min, min) + hit(max, max) : hit(min, max);
      return `<g data-gate="${index}"${wrap ? " data-wrap" : ""}${routing ? " data-routing" : ""}>${hits}${parts.join("")}</g>`;
    }

    const minLayer = Math.floor((ox - start) / col) - 1;
    const maxLayer = Math.ceil((ox + vw - start) / col);
    for (let i = firstColumn(gates, minLayer); i < gates.length; ++i) {
      const [layer, name, sites, , logical] = gates[i];
      if (layer > maxLayer) break;
      if (Math.max(...sites) < first || Math.min(...sites) > last) continue;
      const wrap = mode === "routed" && n > 2 && sites.length === 2 && Math.abs(sites[0] - sites[1]) === n - 1;
      if (wrap && first > 0 && last < n - 1) continue;
      const x = start + (layer + .5) * col - ox;
      symbols += gate(name, sites, x, i, wrap, logical === null);
    }
    svg.style.left = ox + "px";
    svg.style.top = oy + "px";
    svg.setAttribute("width", vw);
    svg.setAttribute("height", vh);
    svg.setAttribute("aria-label", t("diagramLabel", t(mode), n, depth));
    svg.innerHTML = `<g dominant-baseline="central">${wires}${symbols}${ox ? `<rect width="${left}" height="${vh}" fill="var(--canvas)"/>` : ""}${labelsSvg}</g>`;
  }

  function redraw() {
    if (!frame) frame = requestAnimationFrame(draw);
  }

  function changeZoom(value) {
    zoom = Math.max(.6, Math.min(2, Math.round(value * 10) / 10));
    get("zoomLevel").textContent = Math.round(zoom * 100) + "%";
    get("zoomIn").disabled = zoom >= 2;
    get("zoomOut").disabled = zoom <= .6;
    redraw();
  }

  function switchMode(next) {
    mode = next;
    for (const key of ["routed", "logical"]) get(key).setAttribute("aria-pressed", String(key === mode));
    viewport.scrollTo(0, 0);
    redraw();
  }

  for (const key of ["routed", "logical"]) get(key).onclick = () => switchMode(key);
  get("zoomIn").onclick = () => changeZoom(zoom + .2);
  get("zoomOut").onclick = () => changeZoom(zoom - .2);
  get("zoomLevel").onclick = () => changeZoom(1);
  function updateExpanded(open) {
    const button = get("expand");
    button.title = t(open ? "restore" : "expand");
    button.setAttribute("aria-label", button.title);
    setIcon(button, open ? "collapse" : "expand");
    redraw();
  }
  get("expand").onclick = () => {
    if (dialog.open) { dialog.close(); return; }
    dialog.append(element);
    dialog.showModal();
    updateExpanded(true);
    get("expand").focus();
  };
  dialog.onclose = () => {
    onHide();
    home.prepend(element);
    updateExpanded(false);
    get("expand").focus();
  };

  function showGate(event) {
    const group = event.target.closest("[data-gate]");
    if (!group || !model) { onHide(); return; }
    const [layer, op, sites, angle, logical] = model[mode].gates[Number(group.dataset.gate)];
    const routing = logical === null;
    const name = routing ? t("routing") : op.toUpperCase() + (angle ? `(${angle})` : "");
    const qubits = routing ? sites.map(q => occupant(q, layer)) : logical ?? sites;
    const args = qubits.map(q => `q[${q}]`).join(routing ? " ↔ " : ", ");
    const location = mode === "logical" ? t("column", layer + 1) :
      t("layer", layer + 1) + " · " + t(sites.length === 1 ? "site" : "sites", sites.join(", ")) +
      (group.hasAttribute("data-wrap") ? " · " + t("wrap") : "");
    onTip(`${name} ${args}\n${location}`, event);
  }
  svg.addEventListener("pointermove", showGate);
  svg.addEventListener("click", showGate);
  svg.addEventListener("pointerleave", onHide);
  viewport.addEventListener("scroll", () => { onHide(); redraw(); }, {passive: true});
  new ResizeObserver(redraw).observe(viewport);
  function setCircuit(data) {
    model = data;
    visits = model ? indexMoves(model) : [];
    geometry = null;
    canvas.width = 0;
    overview.hidden = true;
    get("diagramEmpty").hidden = !!model;
    viewport.scrollTo(0, 0);
    if (!model) {
      svg.replaceChildren();
      space.style.width = space.style.height = "0";
      svg.setAttribute("width", "0");
      svg.setAttribute("height", "0");
    } else redraw();
  }
  setCircuit.refresh = () => updateExpanded(dialog.open);
  return setCircuit;
}
