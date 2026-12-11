// Interactive Three.js 110-storey 3D collapse, tilt & overboard shedding viewer + 1,000 Hz / 30 fps
// "Missing Jolt" & Crush-Up/Crush-Down chart scrubber for WTC 1 & WTC 2 in reports/forensic/index.html.
(function () {
  "use strict";
  const DATA = window.WTC12_DATA;
  const host = document.getElementById("wtc12-viewer-app");
  if (!DATA || !host || typeof THREE === "undefined") return;

  const ECRL = 1243.0;
  let scene, camera, renderer, controls, animReq = null;
  let lineIntact, lineCrushed, lineShed, footBox, groundGrid;
  let activeRunId = "W1_nist";
  let curT = 0.0, playing = false, speed = 1.0, lastTs = 0;
  let chartMode = "jolt"; // 'jolt' | 'drop' | 'crush' | 'tilt'

  function getRunList(towerFilter) {
    const ids = Object.keys(DATA.keyframes || {});
    if (!towerFilter) return ids;
    return ids.filter((k) => DATA.keyframes[k].tower === towerFilter);
  }

  function buildUI() {
    host.innerHTML = `
      <div class="w12-vbar">
        <label class="w12-lbl">3D Run
          <select id="w12-run-sel"></select>
        </label>
        <button type="button" class="step-btn" id="w12-play-btn">&#9654; Play</button>
        <input type="range" id="w12-time-slider" min="0" max="12" step="0.02" value="0" style="flex:1;min-width:110px">
        <span class="w12-readout" id="w12-t-readout">t = 0.00 s</span>
        <select id="w12-speed-sel" title="Playback speed">
          <option value="0.25">0.25&times;</option>
          <option value="0.5">0.5&times;</option>
          <option value="1" selected>1&times;</option>
        </select>
      </div>
      <div class="w12-cam-bar">
        <span class="muted">Camera:</span>
        <button type="button" class="preset-btn" data-w12cam="iso">3D Isometric</button>
        <button type="button" class="preset-btn" data-w12cam="south">South-West Face</button>
        <button type="button" class="preset-btn" data-w12cam="east">East Tilt Profile</button>
        <button type="button" class="preset-btn" data-w12cam="impact">Impact &amp; Hat Truss</button>
        <button type="button" class="preset-btn" data-w12cam="top">Top-Down Footprint</button>
        <span class="w12-legend">
          <span><i style="background:#1d4ed8"></i>Intact Tube/Core</span>
          <span><i style="background:#d97706"></i>Crushing Zone</span>
          <span><i style="background:#dc2626"></i>Overboard Shed</span>
        </span>
      </div>
      <div id="w12-canvas-wrap" style="position:relative;width:100%;height:420px;background:#cfe2f5;border-bottom:1px solid var(--line)">
        <div id="w12-hud" style="position:absolute;top:10px;left:12px;z-index:4;pointer-events:none;font:12px/1.45 ui-monospace,monospace;color:#e5e7eb;background:rgba(15,19,24,.78);padding:7px 10px;border-radius:6px;border:1px solid rgba(255,255,255,.12)"></div>
        <button type="button" class="cam-reset-btn" id="w12-cam-reset" title="Reset 3D camera to default view">&#8634; Reset Camera</button>
      </div>
      <div class="w12-chart-box" style="padding:10px 14px 16px">
        <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;margin-bottom:6px;font:12.5px system-ui,sans-serif">
          <label>Chart Metric:
            <select id="w12-chart-sel" style="margin-left:4px">
              <option value="jolt">Why No &ldquo;Jolt&rdquo; Appears on 30 fps Video</option>
              <option value="drop">How Far &amp; How Fast the Roof Falls (ft, ft/s)</option>
              <option value="crush">Floors Crushed Above vs. Below Impact</option>
              <option value="tilt">Sideways Tilt (&deg;) &amp; Debris Spilling Outside (%)</option>
            </select>
          </label>
          <span class="small">Click chart to scrub 3D tower</span>
        </div>
        <svg id="w12-svg" viewBox="0 0 640 215" style="width:100%;height:215px;display:block;background:var(--card);border:1px solid var(--line);border-radius:6px;cursor:crosshair"></svg>
      </div>
    `;

    const sel = document.getElementById("w12-run-sel");
    Object.keys(DATA.keyframes || {}).forEach((rid) => {
      const k = DATA.keyframes[rid];
      const opt = document.createElement("option");
      opt.value = rid;
      opt.textContent = `${k.label} [${k.outcome}]`;
      sel.appendChild(opt);
    });
    if (DATA.keyframes[activeRunId]) sel.value = activeRunId;
    else if (sel.options.length) activeRunId = sel.options[0].value;

    sel.addEventListener("change", () => selectRun(sel.value, 0.0, false));
    document.getElementById("w12-play-btn").addEventListener("click", togglePlay);
    document.getElementById("w12-speed-sel").addEventListener("change", (e) => { speed = parseFloat(e.target.value) || 1.0; });
    document.getElementById("w12-time-slider").addEventListener("input", (e) => {
      playing = false;
      updatePlayBtn();
      curT = parseFloat(e.target.value) || 0.0;
      renderAtTime(curT);
    });
    document.getElementById("w12-chart-sel").addEventListener("change", (e) => {
      chartMode = e.target.value;
      drawChart();
    });
    host.querySelectorAll("[data-w12cam]").forEach((btn) => {
      btn.addEventListener("click", () => setCameraPreset(btn.getAttribute("data-w12cam")));
    });
    const resetBtn = document.getElementById("w12-cam-reset");
    if (resetBtn) resetBtn.addEventListener("click", () => setCameraPreset("iso"));
    document.getElementById("w12-svg").addEventListener("click", (e) => {
      const svg = e.currentTarget;
      const pt = svg.getBoundingClientRect();
      const frac = Math.max(0, Math.min(1, ((e.clientX - pt.left) / pt.width * 640 - 52) / (640 - 68)));
      const kf = DATA.keyframes[activeRunId];
      if (!kf || !kf.frames.length) return;
      const tMax = kf.frames[kf.frames.length - 1].t;
      playing = false;
      updatePlayBtn();
      curT = frac * tMax;
      document.getElementById("w12-time-slider").value = curT;
      renderAtTime(curT);
    });
  }

  function initThree() {
    const wrap = document.getElementById("w12-canvas-wrap");
    const w = Math.max(wrap.clientWidth, 320), h = 420;
    scene = new THREE.Scene();

    camera = new THREE.PerspectiveCamera(40, w / h, 20, 450000);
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
    controls.minDistance = 600;
    controls.maxDistance = 68000;

    if (window.WTC_SCENE_ENV) {
      window.WTC_SCENE_ENV.apply(scene, {
        cx: 0, cy: 0, groundSize: 300000, gridSize: 12000, gridDivs: 24,
        skyRadius: 220000, footW: 2540, footD: 2540, roofZ: 16416, compassDist: 4200,
      });
    } else {
      scene.background = new THREE.Color(0xdbe8f5);
      groundGrid = new THREE.GridHelper(8000, 16, 0x64748b, 0x94a3b8);
      groundGrid.rotation.x = Math.PI / 2;
      scene.add(groundGrid);
    }

    const fGeo = new THREE.BufferGeometry();
    const L = ECRL + 24.0, Htop = 16500.0;
    const bv = new Float32Array([
      -L,-L,0, L,-L,0,  L,-L,0, L,L,0,  L,L,0, -L,L,0,  -L,L,0, -L,-L,0,
      -L,-L,Htop, L,-L,Htop,  L,-L,Htop, L,L,Htop,  L,L,Htop, -L,L,Htop,  -L,L,Htop, -L,-L,Htop,
      -L,-L,0, -L,-L,Htop,  L,-L,0, L,-L,Htop,  L,L,0, L,L,Htop,  -L,L,0, -L,L,Htop
    ]);
    fGeo.setAttribute("position", new THREE.BufferAttribute(bv, 3));
    footBox = new THREE.LineSegments(fGeo, new THREE.LineBasicMaterial({ color: 0x334155, transparent: true, opacity: 0.45 }));
    scene.add(footBox);

    lineIntact = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x1d4ed8 }));
    lineCrushed = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xd97706 }));
    lineShed = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xdc2626 }));
    scene.add(lineIntact, lineCrushed, lineShed);

    setCameraPreset("iso");

    const loop = (ts) => {
      animReq = requestAnimationFrame(loop);
      if (playing) {
        const dt = lastTs ? Math.min(0.05, (ts - lastTs) / 1000) : 0.016;
        lastTs = ts;
        const kf = DATA.keyframes[activeRunId];
        const tMax = kf && kf.frames.length ? kf.frames[kf.frames.length - 1].t : 12.0;
        curT += dt * speed;
        if (curT >= tMax) {
          curT = tMax;
          playing = false;
          updatePlayBtn();
        }
        document.getElementById("w12-time-slider").value = curT;
        renderAtTime(curT);
      } else {
        lastTs = ts;
      }
      controls.update();
      renderer.render(scene, camera);
    };
    requestAnimationFrame(loop);

    window.addEventListener("resize", resize);
  }

  function setCameraPreset(preset) {
    if (!camera || !controls) return;
    host.querySelectorAll("[data-w12cam]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-w12cam") === preset);
    });
    camera.up.set(0, 0, 1);
    if (preset === "iso") {
      camera.position.set(14500, -16500, 13200);
      controls.target.set(0, 0, 8200);
    } else if (preset === "south") {
      camera.position.set(-2500, -21000, 9000);
      controls.target.set(0, 0, 8200);
    } else if (preset === "east") {
      camera.position.set(21500, -1500, 9500);
      controls.target.set(0, 0, 9000);
    } else if (preset === "impact") {
      const zMid = activeRunId.startsWith("W2") ? 11200 : 13200;
      camera.position.set(7800, -9200, zMid + 1400);
      controls.target.set(0, 0, zMid);
    } else if (preset === "top") {
      camera.position.set(0, -250, 26500);
      controls.target.set(0, 0, 8000);
    }
    const prevDamp = controls.enableDamping;
    controls.enableDamping = false;
    controls.update();
    controls.enableDamping = prevDamp;
  }

  function interpFrame(kf, t) {
    const fr = kf.frames;
    if (!fr || !fr.length) return null;
    if (t <= fr[0].t) return fr[0].pts;
    if (t >= fr[fr.length - 1].t) return fr[fr.length - 1].pts;
    let i = 0;
    while (i + 1 < fr.length && fr[i + 1].t < t) i++;
    const f0 = fr[i], f1 = fr[i + 1];
    const w = (t - f0.t) / Math.max(f1.t - f0.t, 1e-6);
    const out = new Array(f0.pts.length);
    for (let k = 0; k < f0.pts.length; k++) {
      const a = f0.pts[k], b = f1.pts[k];
      out[k] = [a[0] + w * (b[0] - a[0]), a[1] + w * (b[1] - a[1]), a[2] + w * (b[2] - a[2])];
    }
    return out;
  }

  function renderAtTime(t) {
    const kf = DATA.keyframes[activeRunId];
    if (!kf) return;
    const pts = interpFrame(kf, t);
    const pts0 = kf.frames[0].pts;
    if (!pts) return;

    const nFl = kf.floors.length, nCol = kf.cols.length; // 16 cols: 0..11 perim ring, 12..15 core corners
    const vInt = [], vCr = [], vSh = [];
    const lim = ECRL + 24.0;

    function pushSeg(pA, pB, state) {
      const arr = state === 2 ? vSh : (state === 1 ? vCr : vInt);
      arr.push(pA[0], pA[1], pA[2], pB[0], pB[1], pB[2]);
    }
    function nodeState(idx, flIdx) {
      const p = pts[idx];
      if (Math.abs(p[0]) > lim || Math.abs(p[1]) > lim) return 2;
      if (flIdx > 0) {
        const dz0 = pts0[idx][2] - pts0[idx - nCol][2];
        const dz = p[2] - pts[idx - nCol][2];
        if (dz < 0.72 * dz0) return 1;
      }
      return 0;
    }

    for (let f = 0; f < nFl; f++) {
      const base = f * nCol;
      // Perimeter spandrel ring (0..11):
      for (let c = 0; c < 12; c++) {
        const iA = base + c, iB = base + ((c + 1) % 12);
        pushSeg(pts[iA], pts[iB], Math.max(nodeState(iA, f), nodeState(iB, f)));
      }
      // Core box ring (12, 13, 15, 14):
      const cRing = [12, 13, 15, 14];
      for (let k = 0; k < 4; k++) {
        const iA = base + cRing[k], iB = base + cRing[(k + 1) % 4];
        pushSeg(pts[iA], pts[iB], Math.max(nodeState(iA, f), nodeState(iB, f)));
      }
      // Corner-to-core floor/outrigger ties:
      const ties = [[0, 12], [3, 13], [6, 15], [9, 14]];
      for (const [pIdx, cIdx] of ties) {
        const iA = base + pIdx, iB = base + cIdx;
        pushSeg(pts[iA], pts[iB], Math.max(nodeState(iA, f), nodeState(iB, f)));
      }
      // Vertical columns to next sampled floor:
      if (f + 1 < nFl) {
        for (let c = 0; c < nCol; c++) {
          const iA = base + c, iB = (f + 1) * nCol + c;
          const st = Math.max(nodeState(iB, f + 1), nodeState(iA, f));
          pushSeg(pts[iA], pts[iB], st);
        }
      }
    }

    lineIntact.geometry.setAttribute("position", new THREE.Float32BufferAttribute(vInt, 3));
    lineCrushed.geometry.setAttribute("position", new THREE.Float32BufferAttribute(vCr, 3));
    lineShed.geometry.setAttribute("position", new THREE.Float32BufferAttribute(vSh, 3));

    document.getElementById("w12-t-readout").textContent = `t = ${t.toFixed(2)} s`;
    updateHUD(t);
    drawChart();
  }

  function updateHUD(t) {
    const hud = document.getElementById("w12-hud");
    const tr = DATA.traces[activeRunId];
    if (!hud || !tr) return;
    const t30 = tr.audit_A.t_30fps || [0];
    let idx = 0;
    while (idx + 1 < t30.length && t30[idx + 1] <= t) idx++;
    const dropFt = (tr.audit_A.z110_drop_ft_30fps[idx] || 0).toFixed(1);
    const vFts = (tr.audit_A.v110_ft_s_30fps[idx] || 0).toFixed(1);
    const aG = (tr.audit_A.a110_g_30fps[idx] || 0).toFixed(2);
    const i5 = Math.min((tr.audit_B.nup_20hz || [0]).length - 1, Math.floor(t * 5));
    const nUp = (tr.audit_B.nup_20hz || [0])[Math.max(0, i5)] || 0;
    const nDn = (tr.audit_B.ndown_20hz || [0])[Math.max(0, i5)] || 0;
    const tE = ((tr.audit_C.tilt_east_5hz || [0])[Math.max(0, i5)] || 0).toFixed(1);
    const tS = ((tr.audit_C.tilt_south_5hz || [0])[Math.max(0, i5)] || 0).toFixed(1);
    const sh = (((tr.audit_D.shed_5hz || [0])[Math.max(0, i5)] || 0) * 100).toFixed(1);
    hud.innerHTML = `<b>${tr.label}</b> &middot; <span style="color:#93c5fd">${tr.outcome === "TOTAL" ? "Full Collapse" : tr.outcome}</span><br>` +
      `Roof drop: <b>${dropFt} ft</b> &middot; Speed: <b>${vFts} ft/s</b> &middot; Video accel (30fps): <b>${aG} g</b><br>` +
      `Floors crushed (top / bottom): <b>${nUp} / ${nDn}</b> &middot; Tilt: <b>${tE}&deg;E, ${tS}&deg;S</b> &middot; Debris outside: <b>${sh}%</b>`;
  }

  function drawChart() {
    const svg = document.getElementById("w12-svg");
    const tr = DATA.traces[activeRunId];
    if (!svg || !tr) return;
    const W = 640, H = 215, L = 52, R = 16, T = 16, B = 32;
    const pw = W - L - R, ph = H - T - B;
    const t30 = tr.audit_A.t_30fps || [0, 1];
    const tMax = Math.max(t30[t30.length - 1] || 1, 0.5);
    const sx = (t) => L + (t / tMax) * pw;

    let yMin = -0.5, yMax = 1.5, series = [], yUnit = "", zeroLine = null, refLine = null;
    if (chartMode === "jolt") {
      const a30 = tr.audit_A.a110_g_30fps || [];
      const a1k = tr.audit_A.a110_g_1khz_3s || [];
      const t1k = tr.audit_A.t_1khz_3s || [];
      yMin = Math.min(-0.4, ...a30) - 0.1;
      yMax = Math.max(1.25, ...a30) + 0.1;
      series.push({ t: t1k, y: a1k, color: "rgba(127,180,230,0.35)", width: 1.0, label: "1,000 Hz raw" });
      series.push({ t: t30, y: a30, color: "var(--accent)", width: 2.1, label: "30 fps camera" });
      zeroLine = { y: 0.0, label: "0 g (below = upward jolt)", color: "var(--bad)" };
      refLine = { y: 0.64, label: "Chandler 0.64 g video avg", color: "var(--ok)" };
      yUnit = "g (+down)";
    } else if (chartMode === "drop") {
      const dFt = tr.audit_A.z110_drop_ft_30fps || [];
      const vFt = tr.audit_A.v110_ft_s_30fps || [];
      yMin = 0;
      yMax = Math.max(50, ...dFt, ...vFt) * 1.06;
      series.push({ t: t30, y: dFt, color: "var(--accent)", width: 2.2, label: "Drop (ft)" });
      series.push({ t: t30, y: vFt, color: "var(--warn)", width: 1.8, label: "Speed (ft/s)" });
      yUnit = "ft, ft/s";
    } else if (chartMode === "crush") {
      const nUp = tr.audit_B.nup_20hz || [];
      const nDn = tr.audit_B.ndown_20hz || [];
      const t5 = nUp.map((_, i) => i * 0.2);
      yMin = 0;
      yMax = Math.max(10, ...nUp, ...nDn) * 1.1;
      series.push({ t: t5, y: nDn, color: "var(--bad)", width: 2.2, label: "Crush-down N_down" });
      series.push({ t: t5, y: nUp, color: "var(--warn)", width: 2.2, label: "Crush-up N_up" });
      yUnit = "storeys";
    } else {
      const tE = tr.audit_C.tilt_east_5hz || [];
      const tS = tr.audit_C.tilt_south_5hz || [];
      const sh = (tr.audit_D.shed_5hz || []).map((v) => v * 100);
      const t5 = tE.map((_, i) => i * 0.2);
      yMin = Math.min(-5, ...tE, ...tS) - 2;
      yMax = Math.max(25, ...tE, ...tS, ...sh) + 3;
      series.push({ t: t5, y: tE, color: "var(--accent)", width: 2.1, label: "East tilt (deg)" });
      series.push({ t: t5, y: tS, color: "var(--warn)", width: 1.9, label: "South tilt (deg)" });
      series.push({ t: t5, y: sh, color: "var(--bad)", width: 1.8, label: "Shed mass (%)" });
      yUnit = "deg / %";
    }

    const sy = (v) => T + (1 - (v - yMin) / Math.max(yMax - yMin, 1e-6)) * ph;
    const clampY = (v) => Math.max(T, Math.min(T + ph, sy(v)));

    let out = "";
    for (let k = 0; k <= 4; k++) {
      const v = yMin + (k / 4) * (yMax - yMin), yy = sy(v);
      out += `<line x1="${L}" x2="${W - R}" y1="${yy.toFixed(1)}" y2="${yy.toFixed(1)}" stroke="var(--line)" stroke-width="1"/>`;
      out += `<text x="${L - 6}" y="${(yy + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="var(--muted)">${v.toFixed(1)}</text>`;
    }
    for (let k = 0; k <= 5; k++) {
      const tv = (k / 5) * tMax, xx = sx(tv);
      out += `<text x="${xx.toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="10.5" fill="var(--muted)">${tv.toFixed(1)}s</text>`;
    }
    if (zeroLine && zeroLine.y >= yMin && zeroLine.y <= yMax) {
      const yz = sy(zeroLine.y);
      out += `<rect x="${L}" y="${yz.toFixed(1)}" width="${pw}" height="${(T + ph - yz).toFixed(1)}" fill="rgba(239,68,68,0.07)"/>`;
      out += `<line x1="${L}" x2="${W - R}" y1="${yz.toFixed(1)}" y2="${yz.toFixed(1)}" stroke="${zeroLine.color}" stroke-dasharray="4,3" stroke-width="1.2"/>`;
      out += `<text x="${W - R - 4}" y="${(yz + 12).toFixed(1)}" text-anchor="end" font-size="10" fill="${zeroLine.color}">${zeroLine.label}</text>`;
    }
    if (refLine && refLine.y >= yMin && refLine.y <= yMax) {
      const yr = sy(refLine.y);
      out += `<line x1="${L}" x2="${W - R}" y1="${yr.toFixed(1)}" y2="${yr.toFixed(1)}" stroke="${refLine.color}" stroke-dasharray="5,3" stroke-width="1.3"/>`;
      out += `<text x="${W - R - 4}" y="${(yr - 4).toFixed(1)}" text-anchor="end" font-size="10" fill="${refLine.color}">${refLine.label}</text>`;
    }
    for (const s of series) {
      if (!s.t.length) continue;
      let d = "";
      for (let i = 0; i < s.t.length; i++) {
        if (s.t[i] > tMax) break;
        d += (i === 0 ? "M" : "L") + sx(s.t[i]).toFixed(1) + "," + clampY(s.y[i]).toFixed(1);
      }
      out += `<path d="${d}" fill="none" stroke="${s.color}" stroke-width="${s.width}"/>`;
    }
    const cx = sx(Math.min(curT, tMax));
    out += `<line x1="${cx.toFixed(1)}" x2="${cx.toFixed(1)}" y1="${T}" y2="${T + ph}" stroke="var(--fg)" stroke-width="1.4"/>`;
    out += `<text x="${L + 4}" y="${T + 11}" font-size="10.5" font-weight="600" fill="var(--fg)">${yUnit} &mdash; ${series.map((s) => s.label).join(" vs. ")}</text>`;
    svg.innerHTML = out;
  }

  function updatePlayBtn() {
    const btn = document.getElementById("w12-play-btn");
    if (btn) btn.innerHTML = playing ? "&#10074;&#10074; Pause" : "&#9654; Play";
  }

  function togglePlay() {
    const kf = DATA.keyframes[activeRunId];
    const tMax = kf && kf.frames.length ? kf.frames[kf.frames.length - 1].t : 12.0;
    if (curT >= tMax - 0.05) curT = 0.0;
    playing = !playing;
    updatePlayBtn();
  }

  function selectRun(runId, startT = 0.0, autoPlay = false, mode = null, cam = null) {
    if (!DATA.keyframes[runId]) return;
    activeRunId = runId;
    const sel = document.getElementById("w12-run-sel");
    if (sel) sel.value = runId;
    const kf = DATA.keyframes[runId];
    const tMax = kf.frames.length ? kf.frames[kf.frames.length - 1].t : 12.0;
    const slider = document.getElementById("w12-time-slider");
    if (slider) {
      slider.max = tMax;
      slider.value = startT;
    }
    if (mode) {
      chartMode = mode;
      const cs = document.getElementById("w12-chart-sel");
      if (cs) cs.value = mode;
    }
    if (cam) setCameraPreset(cam);
    curT = startT;
    playing = autoPlay;
    updatePlayBtn();
    renderAtTime(curT);
  }

  function resize() {
    const wrap = document.getElementById("w12-canvas-wrap");
    if (!wrap || !renderer || !camera || wrap.clientWidth < 50) return;
    const w = wrap.clientWidth, h = 420;
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
  }

  buildUI();
  initThree();
  selectRun(activeRunId, 0.0, false);

  window.WTC12_VIEWER = { selectRun, resize, setCameraPreset };
})();

