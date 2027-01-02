"use strict";

(() => {
  const rows = window.agroforestryLeaves;
  if (!rows?.length) return;

  const $ = id => document.getElementById(id);
  const names = { cacao: "Cacao", coffee: "Coffee", shade: "Shade tree" };
  const metrics = {
    aPPFD: {
      label: "Absorbed light", unit: "µmol photons m⁻² s⁻¹", digits: 1,
      palette: ["#103f53", "#137a74", "#66ab5a", "#cfc84c", "#ffe989"]
    },
    A: {
      label: "Net assimilation", unit: "µmol CO₂ m⁻² s⁻¹", digits: 2,
      palette: ["#27265c", "#295f8d", "#178d8a", "#86c570", "#f4e06b"]
    },
    Tleaf: {
      label: "Leaf temperature", unit: "°C", digits: 1,
      palette: ["#235f93", "#6dbbc2", "#f4e2ac", "#ef8734", "#ae3025"]
    },
    H: { label: "Sensible heat", unit: "W m⁻²", digits: 1 },
    LE: { label: "Latent heat", unit: "W m⁻²", digits: 1 },
    sky: { label: "Sky fraction", unit: "", digits: 3 }
  };
  const format = (value, digits) => value.toLocaleString("en", {
    minimumFractionDigits: digits, maximumFractionDigits: digits
  });
  const clamp = (x, min, max) => Math.min(max, Math.max(min, x));
  const centre = points => [0, 1, 2].map(i =>
    points.reduce((sum, p) => sum + p[i], 0) / points.length
  );

  // Keep the colour scale fixed across both simulations, even in a crop-only view.
  for (const leaf of rows) leaf.centre = centre(leaf.outline);
  for (const [key, spec] of Object.entries(metrics)) {
    if (!spec.palette) continue;
    const values = rows.map(leaf => leaf[key]);
    spec.min = Math.min(...values);
    spec.max = Math.max(...values);
    spec.rgb = spec.palette.map(hex => hex.match(/\w\w/g).map(c => parseInt(c, 16)));
  }
  function colour(value, spec) {
    const fraction = (value - spec.min) / (spec.max - spec.min || 1);
    const position = clamp(fraction, 0, 1) * (spec.rgb.length - 1);
    const i = Math.min(Math.floor(position), spec.rgb.length - 2);
    const channels = spec.rgb[i].map((c, j) =>
      Math.round(c + (position - i) * (spec.rgb[i + 1][j] - c))
    );
    return `rgb(${channels.join(",")})`;
  }

  let shade = true;
  let focus = false;
  let metric = "aPPFD";
  let selected = rows.find(leaf => leaf.species === "cacao").id;
  let displayed = [];

  function mean(species, withTree) {
    const crop = rows.filter(leaf =>
      leaf.shade === withTree && leaf.species !== "shade" && (!species || leaf.species === species)
    );
    return crop.reduce((sum, leaf) => sum + leaf.area * leaf[metric], 0) /
           crop.reduce((sum, leaf) => sum + leaf.area, 0);
  }

  // Report temperature changes in degrees. Relative changes use the open plot as reference.
  function change(withTree, open) {
    const spec = metrics[metric];
    const absolute = metric === "Tleaf" || open <= 0;
    const value = (withTree - open) * (absolute ? 1 : 100 / open);
    const sign = value > 0 ? "+" : value < 0 ? "−" : "";
    return sign + format(Math.abs(value), 1) + (absolute ? " " + spec.unit : "%");
  }

  function compare() {
    const spec = metrics[metric];
    const crops = displayed.filter(leaf => leaf.species !== "shade");
    $("cropCount").textContent = crops.length + " leaves";
    $("active").textContent = spec.label + (shade ? " with shade tree" : " under open sky");
    $("mean").textContent = format(mean(null, shade), spec.digits);
    $("meanUnit").textContent = spec.unit;
    $("comparison").innerHTML = ["cacao", "coffee", null].map(species => {
      const open = mean(species, false), shaded = mean(species, true);
      return `<tr>
        <th scope="row">${names[species] || "Both"}</th>
        <td>${format(open, spec.digits)}</td><td>${format(shaded, spec.digits)}</td>
        <td${species ? "" : ' id="delta"'}>${change(shaded, open)}</td>
      </tr>`;
    }).join("");
    for (const row of document.querySelectorAll("table tr")) {
      row.children[1].classList.toggle("active", !shade);
      row.children[2].classList.toggle("active", shade);
    }
    $("variable").textContent = spec.label;
    $("unit").textContent = spec.unit;
    $("bar").style.background = `linear-gradient(90deg, ${spec.palette.join(",")})`;
    $("ticks").innerHTML = [0, 0.25, 0.5, 0.75, 1].map(f => {
      const tick = spec.min + (spec.max - spec.min) * f;
      return `<span>${format(tick, metric === "aPPFD" ? 0 : 1)}</span>`;
    }).join("");
  }

  function reading(leaf) {
    const spec = metrics[metric];
    const value = format(leaf[metric], spec.digits);
    return `${names[leaf.species]} ${leaf.id} · ${value} ${spec.unit}`;
  }
  function inspect() {
    const leaf = displayed.find(row => row.id === selected);
    $("selection").textContent = reading(leaf);
    $("target").value = String(selected);
    $("surface").textContent = format(leaf.area * 10000, 1) + " cm²";
    $("leafReadings").innerHTML = Object.entries(metrics).map(([key, spec]) =>
      `<div class="${key === metric ? "selected" : ""}">
        <dt>${spec.label}</dt>
        <dd>${format(leaf[key], spec.digits)} <small>${spec.unit}</small></dd>
      </div>`
    ).join("");
    if (leaf.species === "shade") {
      $("leafDiff").textContent = "This leaf belongs to the shade tree and has no open-sky counterpart.";
    } else {
      const value = withTree => rows.find(r => r.id === selected && r.shade === withTree)[metric];
      const effect = change(value(true), value(false));
      $("leafDiff").textContent = `${metrics[metric].label} on this leaf · ${effect} with the tree`;
    }
  }

  const view = $("view"), tip = $("tooltip");
  function draw() {
    const width = view.clientWidth, height = view.clientHeight;
    if (!width || !height) return;
    const az = Number($("az").value), el = Number($("el").value);
    $("heading").textContent = az + "°";
    $("elevation").textContent = el + "°";
    const rad = Math.PI / 180;
    const ca = Math.cos(az * rad), sa = Math.sin(az * rad);
    const ce = Math.cos(el * rad), se = Math.sin(el * rad);

    // Orthographic projection. The third coordinate orders the leaves from far to near.
    const project = ([x, y, z]) => [
      x * ca + y * sa, (x * sa - y * ca) * se - z * ce, (x * sa - y * ca) * ce + z * se
    ];
    const ground = [[-1,-1,0], [1,-1,0], [1,1,0], [-1,1,0]];
    const bounds = [...ground, ...displayed.flatMap(leaf => leaf.outline)].map(project);
    const xs = bounds.map(p => p[0]), ys = bounds.map(p => p[1]);
    const left = Math.min(...xs), top = Math.min(...ys);
    const dx = Math.max(...xs) - left, dy = Math.max(...ys) - top;
    const scale = Math.min((width - 36) / dx, (height - 36) / dy);
    function screen(point) {
      const [x, y] = project(point);
      return [width / 2 + scale * (x - left - dx / 2),
              height / 2 + 8 + scale * (y - top - dy / 2)];
    }
    const points = path => path.map(p => screen(p).map(n => n.toFixed(2)).join(",")).join(" ");
    const line = (from, to, cls) => `<polyline class="${cls}" points="${points([from, to])}"/>`;

    let svg = `<polygon class="ground" points="${points(ground)}"/>`;
    for (const r of [-0.5, 0, 0.5]) {
      svg += line([r,-1,0], [r,1,0], "grid");
      svg += line([-1,r,0], [1,r,0], "grid");
    }
    if (el < 65) {
      const limit = shade && !focus ? 3 : 1;
      for (let i = 0; i <= limit; i++) {
        const y = screen([0,0,i])[1];
        svg += `<text class="rail" x="6" y="${y + 3}">${i} m</text>
                <path class="grid" d="M29 ${y}h9"/>`;
      }
    }

    // Stems give visual context only. Only the exported polygons take part in light transport.
    const labels = [];
    for (const species of Object.keys(names)) {
      const leaves = displayed.filter(leaf => leaf.species === species);
      if (!leaves.length) continue;
      const [x, y, z] = centre(leaves.map(leaf => leaf.centre));
      const highest = Math.max(...leaves.map(leaf => leaf.centre[2]));
      svg += line([x,y,0], [x,y,highest - 0.14], "stem");
      for (const leaf of leaves) svg += line([x,y,leaf.centre[2] - 0.14], leaf.centre, "twig");
      if (el < 47 && Math.abs(ca) > 0.52) {
        const tx = screen([x,y,z])[0];
        const ty = Math.min(...leaves.flatMap(leaf => leaf.outline).map(p => screen(p)[1])) - 8;
        labels.push(`<text class="pin" x="${tx}" y="${ty}">${names[species]}</text>`);
      }
    }
    const layers = displayed.map(leaf => ({ leaf, depth: project(leaf.centre)[2] }));
    layers.sort((a, b) => a.depth - b.depth);
    for (const {leaf} of layers) {
      svg += `<polygon data-id="${leaf.id}" points="${points(leaf.outline)}"
                       fill="${colour(leaf[metric], metrics[metric])}"/>`;
    }
    const current = displayed.find(leaf => leaf.id === selected);
    const [cx, cy] = screen(current.centre);
    const outline = points(current.outline);
    view.innerHTML = svg + labels.join("") + `<g class="marker">
      <polygon points="${outline}" stroke="white" stroke-width="4"/>
      <polygon points="${outline}" stroke="#112f2b" stroke-width="2"/>
      <circle r="3" cx="${cx}" cy="${cy}" fill="#112f2b" stroke="white" stroke-width="1.5"/>
    </g>`;
  }

  function refresh() {
    displayed = rows.filter(leaf => leaf.shade === shade && (!focus || leaf.species !== "shade"))
                    .sort((a, b) => a.id - b.id);
    if (!displayed.some(leaf => leaf.id === selected)) selected = displayed[0].id;
    for (const button of document.querySelectorAll("[data-shade]")) {
      button.setAttribute("aria-pressed", button.dataset.shade === String(shade));
    }
    for (const button of document.querySelectorAll("[data-metric]")) {
      button.setAttribute("aria-pressed", button.dataset.metric === metric);
    }
    $("focus").hidden = !shade;
    $("focus").setAttribute("aria-pressed", focus);
    $("focus").textContent = focus ? "Show tree" : "Focus on crops";
    $("badge").textContent = focus ? "Shade retained" : displayed.length + " leaves";
    $("target").innerHTML = displayed.map(leaf =>
      `<option value="${leaf.id}">${names[leaf.species]} · Leaf ${leaf.id}</option>`
    ).join("");
    tip.hidden = true;
    compare();
    inspect();
    draw();
  }
  function select(id) {
    selected = id;
    inspect();
    draw();
  }
  function step(direction) {
    const index = displayed.findIndex(leaf => leaf.id === selected);
    select(displayed[(index + direction + displayed.length) % displayed.length].id);
  }

  for (const button of document.querySelectorAll("[data-shade]")) {
    button.onclick = () => {
      shade = button.dataset.shade === "true";
      focus = false;
      refresh();
    };
  }
  for (const button of document.querySelectorAll("[data-metric]")) {
    button.onclick = () => {
      metric = button.dataset.metric;
      refresh();
    };
  }
  $("target").onchange = e => select(Number(e.target.value));
  $("prev").onclick = () => step(-1);
  $("next").onclick = () => step(1);
  $("az").oninput = $("el").oninput = draw;
  $("focus").onclick = () => {
    focus = !focus;
    refresh();
  };
  $("overview").onclick = () => {
    $("az").value = $("az").defaultValue;
    $("el").value = $("el").defaultValue;
    focus = false;
    refresh();
  };

  let drag = null;
  view.onpointerdown = e => {
    if (!e.isPrimary || e.button !== 0) return;
    drag = {
      pointer: e.pointerId, x: e.clientX, y: e.clientY, leaf: e.target.dataset.id,
      az: Number($("az").value), el: Number($("el").value), moved: false
    };
    view.setPointerCapture(e.pointerId);
    view.classList.add("drag");
    tip.hidden = true;
  };
  view.onpointermove = e => {
    if (drag && drag.pointer === e.pointerId) {
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      if (!drag.moved && Math.hypot(dx, dy) < 5) return;
      drag.moved = true;
      $("az").value = (drag.az - dx * 0.6 + 720) % 360;
      $("el").value = clamp(drag.el + dy * 0.35, 0, 90);
      draw();
    } else if (!drag && e.pointerType === "mouse") {
      const leaf = displayed.find(row => row.id === Number(e.target.dataset.id));
      tip.hidden = !leaf;
      if (!leaf) return;
      const box = view.getBoundingClientRect();
      tip.textContent = reading(leaf);
      tip.style.left = clamp(e.clientX - box.left + 10, 4, box.width - tip.offsetWidth - 4) + "px";
      tip.style.top = Math.max(4, e.clientY - box.top - tip.offsetHeight - 8) + "px";
    }
  };
  view.onpointerleave = () => { tip.hidden = true; };
  view.onpointerup = e => {
    if (drag && drag.pointer === e.pointerId && !drag.moved && drag.leaf) select(Number(drag.leaf));
  };
  view.onlostpointercapture = () => {
    drag = null;
    view.classList.remove("drag");
  };

  $("unavailable").hidden = true;
  $("explorer").hidden = false;
  refresh();
  new ResizeObserver(draw).observe(view);
})();
