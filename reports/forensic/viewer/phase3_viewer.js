// Interactive Three.js 47-storey WTC 7 Phase 3 3D collapse viewer & time-history scrubber
// for reports/forensic/index.html (uses window.WTC7_P3_DATA from phase3_bundle.js).
(function () {
  "use strict";
  const DATA = window.WTC7_P3_DATA;
  const host = document.getElementById("phase3-viewer-app");
  if (!DATA || !host || typeof THREE === "undefined") return;

  const CX = 2122.0, CY = 832.0, CZ = 3700.0;
  let scene, camera, renderer, controls, animReq = null, camFov = null, wtc7Facade = null;
  let linePerim, lineCore, lineCol79, linePent, groundGrid;
  let activeRunId = "D0";
  let curT = 0.0, playing = false, speed = 1.0, lastTs = 0;

  function buildUI() {
    host.innerHTML = `
      <div class="w12-vbar">
        <label class="w12-lbl">Phase 3 Run
          <select id="p3-run-sel"></select>
        </label>
        <button type="button" class="step-btn" id="p3-play-btn">&#9654; Play</button>
        <input type="range" id="p3-time-slider" min="0" max="12" step="0.05" value="0" style="flex:1;min-width:110px">
        <span class="w12-readout" id="p3-t-readout">t = 0.00 s</span>
        <select id="p3-speed-sel" title="Playback speed">
          <option value="0.25">0.25&times;</option>
          <option value="0.5">0.5&times;</option>
          <option value="1" selected>1&times;</option>
        </select>
      </div>
      <div class="w12-cam-bar">
        <span class="muted">Camera:</span>
        <button type="button" class="preset-btn" data-p3cam="iso">Iso NE</button>
        <button type="button" class="preset-btn" data-p3cam="north">North Face</button>
        <button type="button" class="preset-btn" data-p3cam="east">East Face (Col 79)</button>
        <button type="button" class="preset-btn" data-p3cam="top">Top-Down</button>
        <span style="display:inline-flex;align-items:center;gap:5px;margin-left:6px;padding-left:8px;border-left:1px solid var(--line)">
          <label style="display:inline-flex;align-items:center;gap:4px;cursor:pointer;white-space:nowrap"><input type="checkbox" id="p3-tex-chk" checked> Texture</label>
          <input type="range" id="p3-tex-op" min="0" max="1" step="0.05" value="0.65" title="WTC 7 facade texture opacity" style="width:68px;vertical-align:middle">
          <span class="small" id="p3-tex-val" style="min-width:30px">65%</span>
        </span>
        <span class="w12-legend">
          <span><i style="background:#1d4ed8"></i>Perimeter</span>
          <span><i style="background:#0f766e"></i>Interior Core</span>
          <span><i style="background:#dc2626"></i>Column 79</span>
          <span><i style="background:#d97706"></i>Penthouses</span>
        </span>
      </div>
      <div id="p3-canvas-wrap" style="position:relative;width:100%;height:420px;background:#cfe2f5;border-bottom:1px solid var(--line)">
        <div id="p3-hud" style="position:absolute;top:10px;left:12px;z-index:4;pointer-events:none;font:12px/1.45 ui-monospace,monospace;color:#e5e7eb;background:rgba(15,19,24,.78);padding:7px 10px;border-radius:6px;border:1px solid rgba(255,255,255,.12)"></div>
        <button type="button" class="cam-reset-btn" id="p3-cam-reset" title="Reset 3D camera to default view">&#8634; Reset Camera</button>
      </div>
      <div style="padding:10px 14px 16px">
        <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;margin-bottom:6px;font:12.5px system-ui,sans-serif">
          <span><b>Vertical Drops vs. Time (ft):</b> Col 79 (red), East Penthouse (amber), North Roofline (blue)</span>
          <span class="small">Click chart to scrub 3D WTC 7</span>
        </div>
        <svg id="p3-svg" viewBox="0 0 640 215" style="width:100%;height:215px;display:block;background:var(--card);border:1px solid var(--line);border-radius:6px;cursor:crosshair"></svg>
      </div>
    `;

    const RUN_LABELS = {
      D0: "NIST Baseline: Col 79 Unbraced 9 Storeys (20 °C)",
      RC: "NIST Classic Cut: Col 79 Removed Fl 11–13",
      RU: "UAF Benchmark: Cols 79–81 Removed Fl 6–13",
      RU_debris: "UAF Benchmark + WTC 1 Debris Damage",
    };

    const sel = document.getElementById("p3-run-sel");
    Object.keys(DATA.keyframes || {}).forEach((rid) => {
      const k = DATA.keyframes[rid];
      const opt = document.createElement("option");
      opt.value = rid;
      opt.textContent = RUN_LABELS[rid] || `${k.label} [${k.outcome}]`;
      sel.appendChild(opt);
    });
    if (DATA.keyframes[activeRunId]) sel.value = activeRunId;
    else if (sel.options.length) activeRunId = sel.options[0].value;

    sel.addEventListener("change", () => selectRun(sel.value, 0.0, false));
    document.getElementById("p3-play-btn").addEventListener("click", togglePlay);
    document.getElementById("p3-speed-sel").addEventListener("change", (e) => {
      speed = parseFloat(e.target.value) || 1.0;
    });
    document.getElementById("p3-time-slider").addEventListener("input", (e) => {
      playing = false;
      updatePlayBtn();
      curT = parseFloat(e.target.value) || 0.0;
      renderAtTime(curT);
    });
    host.querySelectorAll("[data-p3cam]").forEach((btn) => {
      btn.addEventListener("click", () => setCameraPreset(btn.getAttribute("data-p3cam")));
    });
    const p3ResetBtn = document.getElementById("p3-cam-reset");
    if (p3ResetBtn) p3ResetBtn.addEventListener("click", () => setCameraPreset("iso"));
    const texChk = document.getElementById("p3-tex-chk");
    const texOp = document.getElementById("p3-tex-op");
    const texVal = document.getElementById("p3-tex-val");
    if (texChk && texOp && texVal) {
      texChk.addEventListener("change", () => {
        if (wtc7Facade) wtc7Facade.setEnabled(texChk.checked);
        texOp.style.opacity = texChk.checked ? "1" : "0.45";
      });
      texOp.addEventListener("input", () => {
        const v = parseFloat(texOp.value) || 0;
        texVal.textContent = `${Math.round(v * 100)}%`;
        if (v > 0 && !texChk.checked) {
          texChk.checked = true;
          texOp.style.opacity = "1";
          if (wtc7Facade) wtc7Facade.setEnabled(true);
        }
        if (wtc7Facade) wtc7Facade.setOpacity(v);
      });
    }
    document.getElementById("p3-svg").addEventListener("click", (e) => {
      const svg = e.currentTarget;
      const pt = svg.getBoundingClientRect();
      const frac = Math.max(0, Math.min(1, ((e.clientX - pt.left) / pt.width * 640 - 52) / (640 - 68)));
      const kf = DATA.keyframes[activeRunId];
      if (!kf || !kf.frames.length) return;
      const tMax = kf.frames[kf.frames.length - 1].t;
      playing = false;
      updatePlayBtn();
      curT = frac * tMax;
      document.getElementById("p3-time-slider").value = curT;
      renderAtTime(curT);
    });
  }

  function initThree() {
    const wrap = document.getElementById("p3-canvas-wrap");
    const w = Math.max(wrap.clientWidth, 320), h = 420;
    scene = new THREE.Scene();

    camera = new THREE.PerspectiveCamera(40, w / h, 20, 400000);
    camera.up.set(0, 0, 1); // must be set BEFORE OrbitControls so +Z stays Up
    renderer = new THREE.WebGLRenderer({ antialias: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h);
    wrap.appendChild(renderer.domElement);

    controls = new THREE.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.minPolarAngle = 0.04;
    controls.maxPolarAngle = Math.PI * 0.495;
    controls.minDistance = 400;
    controls.maxDistance = 42000;

    if (window.WTC_SCENE_ENV) {
      window.WTC_SCENE_ENV.apply(scene, {
        cx: CX, cy: CY, groundSize: 240000, gridSize: 10000, gridDivs: 20,
        skyRadius: 180000, footW: 4200, footD: 2100, roofZ: 7334, compassDist: 3600,
      });
      window.WTC_SCENE_ENV.addWtc7Neighbors(scene);
      camFov = window.WTC_SCENE_ENV.addVideoCameraFov(scene);
      const texChk = document.getElementById("p3-tex-chk");
      const texOp = document.getElementById("p3-tex-op");
      wtc7Facade = window.WTC_SCENE_ENV.createWtc7Facade(scene, {
        enabled: texChk ? texChk.checked : true,
        opacity: texOp ? parseFloat(texOp.value) : 0.65,
      });
    } else {
      scene.background = new THREE.Color(0xdbe8f5);
      groundGrid = new THREE.GridHelper(9000, 18, 0x64748b, 0x94a3b8);
      groundGrid.rotation.x = Math.PI / 2;
      groundGrid.position.set(CX, CY, 0);
      scene.add(groundGrid);
    }

    linePerim = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x1d4ed8 }));
    lineCore = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x0f766e, transparent: true, opacity: 0.80 }));
    lineCol79 = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xdc2626 }));
    linePent = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xd97706 }));
    scene.add(linePerim, lineCore, lineCol79, linePent);

    setCameraPreset("iso");

    const loop = (ts) => {
      animReq = requestAnimationFrame(loop);
      if (playing) {
        const dt = lastTs ? Math.min(0.05, (ts - lastTs) / 1000) : 0.016;
        lastTs = ts;
        const kf = DATA.keyframes[activeRunId];
        const tMax = kf && kf.frames.length ? kf.frames[kf.frames.length - 1].t : 10.0;
        curT += dt * speed;
        if (curT >= tMax) {
          curT = tMax;
          playing = false;
          updatePlayBtn();
        }
        document.getElementById("p3-time-slider").value = curT;
        renderAtTime(curT);
      } else {
        lastTs = ts;
      }
      controls.update();
      if (camFov) camFov.updateVisibility(camera);
      renderer.render(scene, camera);
    };
    requestAnimationFrame(loop);
    window.addEventListener("resize", resize);
  }

  function setCameraPreset(preset) {
    if (!camera || !controls) return;
    host.querySelectorAll("[data-p3cam]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-p3cam") === preset);
    });
    camera.up.set(0, 0, 1);
    if (preset === "iso") {
      camera.position.set(7600, 6200, 7400);
      controls.target.set(CX, CY, CZ);
    } else if (preset === "north") {
      camera.position.set(CX, 7800, 4100);
      controls.target.set(CX, CY, CZ);
    } else if (preset === "east") {
      camera.position.set(8200, CY, 4100);
      controls.target.set(2700, CY, CZ);
    } else if (preset === "top") {
      camera.position.set(CX, CY - 200, 13500);
      controls.target.set(CX, CY, CZ);
    }
    const prevDamp = controls.enableDamping;
    controls.enableDamping = false;
    controls.update();
    controls.enableDamping = prevDamp;
  }

  function interpPts(kf, t) {
    const fr = kf.frames;
    if (!fr || !fr.length) return null;
    if (t <= fr[0].t) return fr[0].pts;
    if (t >= fr[fr.length - 1].t) return fr[fr.length - 1].pts;
    let i = 0;
    while (i + 1 < fr.length && fr[i + 1].t < t) i++;
    const f0 = fr[i], f1 = fr[i + 1];
    const w = (t - f0.t) / Math.max(f1.t - f0.t, 1e-6);
    const a = f0.pts, b = f1.pts;
    const out = new Float32Array(a.length);
    for (let k = 0; k < a.length; k++) out[k] = a[k] + w * (b[k] - a[k]);
    return out;
  }

  function buildBuf(pts, segs) {
    const out = new Float32Array(segs.length * 3);
    for (let i = 0; i < segs.length; i++) {
      const p3 = segs[i] * 3;
      const o3 = i * 3;
      out[o3] = pts[p3];
      out[o3 + 1] = pts[p3 + 1];
      out[o3 + 2] = pts[p3 + 2];
    }
    return out;
  }

  function renderAtTime(t) {
    const kf = DATA.keyframes[activeRunId];
    if (!kf) return;
    const pts = interpPts(kf, t);
    if (!pts) return;

    linePerim.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.perim_segs), 3));
    lineCore.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.core_segs), 3));
    lineCol79.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.col79_segs), 3));
    linePent.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.pent_segs), 3));
    if (wtc7Facade) wtc7Facade.update(kf, pts);

    document.getElementById("p3-t-readout").textContent = `t = ${t.toFixed(2)} s`;
    updateHUD(t);
    drawChart();
  }

  function updateHUD(t) {
    const hud = document.getElementById("p3-hud");
    const tr = DATA.traces[activeRunId];
    if (!hud || !tr) return;
    const TITLE_MAP = {
      D0: "NIST Baseline (Col 79 Unbraced 9 Storeys)",
      RC: "NIST Classic Cut (Col 79 Fl 11–13)",
      RU: "UAF 3-Column Cut (Cols 79–81)",
      RU_debris: "UAF 3-Column Cut + WTC 1 Debris",
    };
    const h = tr.history || {};
    const ts = h.t || [0];
    let idx = 0;
    while (idx + 1 < ts.length && ts[idx + 1] <= t) idx++;
    const nFt = ((h.north_drop_in || [0])[idx] / 12.0).toFixed(1);
    const epFt = ((h.east_pent_drop_in || [0])[idx] / 12.0).toFixed(1);
    const c79Ft = ((h.col79_drop_in || [0])[idx] / 12.0).toFixed(1);
    const ev = tr.events || {};
    let stage = "Initial Equilibrium";
    if (ev.G4 != null && t >= ev.G4) stage = "Full Building Collapse (All 24 Core Cols Down)";
    else if (ev.G5 != null && t >= ev.G5) stage = "North Exterior Wall Dropping";
    else if (ev.G2 != null && t >= ev.G2) stage = `East Penthouse Falling (Col ${tr.g3_first_col || "76"} Failed)`;
    else if (ev.G1 != null && t >= ev.G1) stage = "Column 79 Buckled / Lost Support";
    hud.innerHTML = `<b>${TITLE_MAP[activeRunId] || tr.label}</b> &middot; <span style="color:#93c5fd">Full Collapse</span><br>` +
      `Stage: <b>${stage}</b><br>` +
      `Drops &mdash; Col 79: <b>${c79Ft} ft</b> &middot; E-Penthouse: <b>${epFt} ft</b> &middot; North Wall: <b>${nFt} ft</b>`;
  }

  function drawChart() {
    const svg = document.getElementById("p3-svg");
    const tr = DATA.traces[activeRunId];
    if (!svg || !tr) return;
    const h = tr.history || {};
    const ts = h.t || [0, 1];
    const tMax = Math.max(ts[ts.length - 1] || 1.0, 0.5);
    const c79 = (h.col79_drop_in || []).map((v) => v / 12.0);
    const ep = (h.east_pent_drop_in || []).map((v) => v / 12.0);
    const nr = (h.north_drop_in || []).map((v) => v / 12.0);

    const W = 640, H = 215, L = 52, R = 16, T = 16, B = 32;
    const pw = W - L - R, ph = H - T - B;
    const yMin = -5;
    const yMax = Math.max(40, ...c79, ...ep, ...nr) * 1.05;
    const sx = (t) => L + (t / tMax) * pw;
    const sy = (v) => T + (1 - (v - yMin) / Math.max(yMax - yMin, 1e-6)) * ph;
    const clampY = (v) => Math.max(T, Math.min(T + ph, sy(v)));

    let out = "";
    for (let k = 0; k <= 4; k++) {
      const v = yMin + (k / 4) * (yMax - yMin), yy = sy(v);
      out += `<line x1="${L}" x2="${W - R}" y1="${yy.toFixed(1)}" y2="${yy.toFixed(1)}" stroke="var(--line)" stroke-width="1"/>`;
      out += `<text x="${L - 6}" y="${(yy + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="var(--muted)">${v.toFixed(0)}</text>`;
    }
    for (let k = 0; k <= 5; k++) {
      const tv = (k / 5) * tMax, xx = sx(tv);
      out += `<text x="${xx.toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="10.5" fill="var(--muted)">${tv.toFixed(1)}s</text>`;
    }
    const series = [
      { y: c79, color: "var(--bad)", label: "Col 79" },
      { y: ep, color: "var(--warn)", label: "East Penthouse" },
      { y: nr, color: "var(--accent)", label: "North Roofline" },
    ];
    for (const s of series) {
      if (!s.y.length) continue;
      let d = "";
      for (let i = 0; i < ts.length; i++) {
        d += (i === 0 ? "M" : "L") + sx(ts[i]).toFixed(1) + "," + clampY(s.y[i]).toFixed(1);
      }
      out += `<path d="${d}" fill="none" stroke="${s.color}" stroke-width="2.0"/>`;
    }
    const cx = sx(Math.min(curT, tMax));
    out += `<line x1="${cx.toFixed(1)}" x2="${cx.toFixed(1)}" y1="${T}" y2="${T + ph}" stroke="var(--fg)" stroke-width="1.4"/>`;
    out += `<text x="${L + 4}" y="${T + 11}" font-size="10.5" font-weight="600" fill="var(--fg)">ft drop &mdash; Col 79 (red) vs. E-Penthouse (amber) vs. North Roof (blue)</text>`;
    svg.innerHTML = out;
  }

  function updatePlayBtn() {
    const btn = document.getElementById("p3-play-btn");
    if (btn) btn.innerHTML = playing ? "&#10074;&#10074; Pause" : "&#9654; Play";
  }

  function togglePlay() {
    const kf = DATA.keyframes[activeRunId];
    const tMax = kf && kf.frames.length ? kf.frames[kf.frames.length - 1].t : 10.0;
    if (curT >= tMax - 0.05) curT = 0.0;
    playing = !playing;
    updatePlayBtn();
  }

  function selectRun(runId, startT = 0.0, autoPlay = false, cam = null) {
    if (!DATA.keyframes[runId]) return;
    activeRunId = runId;
    const sel = document.getElementById("p3-run-sel");
    if (sel) sel.value = runId;
    const kf = DATA.keyframes[runId];
    const tMax = kf.frames.length ? kf.frames[kf.frames.length - 1].t : 10.0;
    const slider = document.getElementById("p3-time-slider");
    if (slider) {
      slider.max = tMax;
      slider.value = startT;
    }
    if (cam) setCameraPreset(cam);
    curT = startT;
    playing = autoPlay;
    updatePlayBtn();
    renderAtTime(curT);
  }

  function resize() {
    const wrap = document.getElementById("p3-canvas-wrap");
    if (!wrap || !renderer || !camera || wrap.clientWidth < 50) return;
    const w = wrap.clientWidth, h = 420;
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
  }

  buildUI();
  initThree();
  selectRun(activeRunId, 0.0, false);

  window.WTC7_P3_VIEWER = { selectRun, resize, setCameraPreset };
})();

