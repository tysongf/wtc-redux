// Synchronized side-by-side comparison: actual 9/11 WTC 7 North Face collapse video
// vs. Phase 3 3D structural simulation (uses window.WTC7_P3_DATA from phase3_bundle.js).
(function () {
  "use strict";
  const DATA = window.WTC7_P3_DATA;
  const host = document.getElementById("wtc7-compare-app");
  if (!DATA || !host || typeof THREE === "undefined") return;

  // Video timestamps calibrated from WTC7_CBS2_WEST_UNCOMP-new.mp4 (540x360, 29.97 fps, 16.92 s)
  const VID_EP = 1.60;   // East Penthouse begins dropping
  const VID_NW = 8.60;   // North exterior wall begins dropping across full width
  const VID_GONE = 12.80; // Main north roofline disappears behind foreground buildings
  const VID_DUR = 16.90;

  const CX = 2118.0, CY = 842.5, CZ = 3700.0;

  const RUN_LABELS = {
    D0: "D0 — NIST Baseline (Col 79 Unbraced 9 Storeys, 20 °C)",
    RC: "RC — NIST Classic Cut (Col 79 Fl 11–13 Removed)",
    RU: "RU — UAF Benchmark (Cols 79–81 Removed Fl 6–13)",
    RU_debris: "RU_debris — UAF Benchmark + WTC 1 Debris",
  };

  let scene, camera, renderer, controls, videoEl, neighborsGroup, camFov, wtc7Facade = null;
  let linePerim, lineCore, lineCol79, linePent, groundGrid;
  let activeRunId = "D0";
  let curRelT = 0.0;
  let playing = false;
  let playRequested = false;
  let speed = 0.5;
  let lastTs = 0;
  let settingPreset = false;

  function setSimOrientVisible(vis) {
    const el = document.getElementById("cmp-sim-orient");
    if (el) el.style.display = vis ? "" : "none";
  }

  // Cached per-run geometry lookups (5 eastmost and 5 westmost north-roofline nodes)
  const roofNodeCache = {};

  function getRoofNodes(runId) {
    if (roofNodeCache[runId]) return roofNodeCache[runId];
    const kf = DATA.keyframes[runId];
    if (!kf || !kf.frames || !kf.frames.length) return null;
    const pts0 = kf.frames[0].pts;
    const n = Math.floor(pts0.length / 3);
    let ymax = -1e9;
    for (let i = 0; i < n; i++) {
      const y = pts0[3 * i + 1];
      if (y > ymax) ymax = y;
    }
    const northRoof = [];
    for (let i = 0; i < n; i++) {
      const z = pts0[3 * i + 2];
      const y = pts0[3 * i + 1];
      if (z >= 7200 && z <= 7450 && y >= ymax - 100) {
        northRoof.push({ i, x: pts0[3 * i], z });
      }
    }
    northRoof.sort((a, b) => b.x - a.x);
    const east = northRoof.slice(0, Math.min(5, northRoof.length));
    const west = northRoof.slice(Math.max(0, northRoof.length - 5));
    const out = { east, west };
    roofNodeCache[runId] = out;
    return out;
  }

  function simDropsAtPts(runId, pts) {
    const rn = getRoofNodes(runId);
    if (!rn || !rn.east.length || !rn.west.length) return { eastFt: 0, westFt: 0 };
    let eSum = 0, wSum = 0;
    for (const nd of rn.east) eSum += (nd.z - pts[3 * nd.i + 2]) / 12.0;
    for (const nd of rn.west) wSum += (nd.z - pts[3 * nd.i + 2]) / 12.0;
    return {
      eastFt: eSum / rn.east.length,
      westFt: wSum / rn.west.length,
    };
  }

  function onsetTime(runId, histKey, threshFt = 1.0) {
    const tr = DATA.traces[runId];
    const h = tr && tr.history;
    if (!h || !h.t || !h[histKey] || h.t.length < 2) return null;
    const ts = h.t, vals = h[histKey];
    for (let i = 0; i < ts.length; i++) {
      const ft = vals[i] / 12.0;
      if (ft >= threshFt) {
        if (i === 0) return ts[0];
        const prevFt = vals[i - 1] / 12.0;
        const frac = (threshFt - prevFt) / Math.max(ft - prevFt, 1e-6);
        return ts[i - 1] + frac * (ts[i] - ts[i - 1]);
      }
    }
    return null;
  }

  function simBounds(runId) {
    const kf = DATA.keyframes[runId];
    const tMax = kf && kf.frames.length ? kf.frames[kf.frames.length - 1].t : 11.75;
    const tr = DATA.traces[runId] || {};
    const ev = tr.events || {};
    const simAnchor = onsetTime(runId, "east_pent_drop_in", 1.0) ?? (ev.G2 ?? 2.43);
    const vidAnchor = VID_EP;
    const relMin = Math.max(-vidAnchor, -simAnchor - 0.5);
    const relMax = Math.max(tMax - simAnchor, VID_GONE + 1.5 - vidAnchor);
    return { tMax, simAnchor, vidAnchor, relMin, relMax, ev };
  }

  function clamp(v, lo, hi) {
    return Math.max(lo, Math.min(hi, v));
  }

  function buildUI() {
    host.innerHTML = `
      <div class="w12-vbar">
        <button type="button" class="step-btn" id="cmp-play-btn">&#9654; Play Synced</button>
        <label class="w12-lbl">Sim Model
          <select id="cmp-run-sel"></select>
        </label>
        <input type="range" id="cmp-slider" min="-1.6" max="12.7" step="0.02" value="0" style="flex:1;min-width:120px">
        <span class="w12-readout" id="cmp-t-readout" style="min-width:92px">&Delta;t = +0.00 s</span>
        <select id="cmp-speed-sel" title="Playback speed">
          <option value="0.25">0.25&times;</option>
          <option value="0.5" selected>0.5&times;</option>
          <option value="1">1&times;</option>
        </select>
      </div>
      <div class="w12-cam-bar cmp-milestones">
        <span class="muted">Jump to:</span>
        <button type="button" class="preset-btn active" data-cmp-jump="ep">0.0 s &middot; East Penthouse Drops</button>
        <button type="button" class="preset-btn" data-cmp-jump="peel">+2.5 s &middot; East Peels Early</button>
        <button type="button" class="preset-btn" data-cmp-jump="north">+7.0 s &middot; Real North Wall Drops</button>
        <button type="button" class="preset-btn" data-cmp-jump="mid">+9.5 s &middot; Mid-Collapse</button>
        <span style="display:inline-flex;align-items:center;gap:5px;margin-left:6px;padding-left:8px;border-left:1px solid var(--line)">
          <label style="display:inline-flex;align-items:center;gap:4px;cursor:pointer;white-space:nowrap"><input type="checkbox" id="cmp-tex-chk" checked> WTC 7 Texture</label>
          <input type="range" id="cmp-tex-op" min="0" max="1" step="0.05" value="0.65" title="WTC 7 facade texture opacity" style="width:68px;vertical-align:middle">
          <span class="small" id="cmp-tex-val" style="min-width:30px">65%</span>
        </span>
        <span class="w12-legend" style="margin-left:auto">
          <span><i style="background:#1d4ed8"></i>Perimeter</span>
          <span><i style="background:#0f766e"></i>Core</span>
          <span><i style="background:#dc2626"></i>Col 79</span>
          <span><i style="background:#d97706"></i>Penthouses</span>
        </span>
      </div>
      <div class="cmp-grid">
        <div class="cmp-panel">
          <div class="cmp-phead">
            <b>Actual 9/11 Video &mdash; North Face</b>
            <span class="small" id="cmp-vid-meta">29.97 fps &middot; East Left / West Right</span>
          </div>
          <div class="cmp-stage">
            <video id="cmp-video" class="cmp-video" src="assets/wtc7_north_face.mp4" poster="assets/wtc7_north_face_poster.jpg" preload="auto" muted playsinline></video>
            <div class="cmp-orient"><span>&larr; EAST (Col 79 side)</span><span>WEST &rarr;</span></div>
          </div>
          <div id="cmp-vid-hud" class="cmp-status"></div>
        </div>
        <div class="cmp-panel">
          <div class="cmp-phead">
            <b>Phase 3 Simulation</b>
            <span>
              <label class="small" style="display:inline-flex;align-items:center;gap:4px;margin-right:6px;cursor:pointer"><input type="checkbox" id="cmp-neighbors-chk" checked> Foreground bldgs</label>
              <button type="button" class="preset-btn active" data-cmpcam="match">Match Video</button>
              <button type="button" class="preset-btn" data-cmpcam="full">Full Building</button>
              <button type="button" class="preset-btn" data-cmpcam="iso">Iso NE</button>
            </span>
          </div>
          <div class="cmp-stage" id="cmp-canvas-wrap">
            <button type="button" class="cam-reset-btn" id="cmp-cam-reset" title="Reset 3D camera to calibrated video match">&#8634; Reset Camera</button>
            <div class="cmp-orient" id="cmp-sim-orient"><span>&larr; EAST (Col 79 side)</span><span>WEST &rarr;</span></div>
          </div>
          <div id="cmp-sim-hud" class="cmp-status"></div>
        </div>
      </div>
      <div style="padding:10px 14px 16px">
        <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;margin-bottom:6px;font:12.5px system-ui,sans-serif">
          <span><b>East vs. West North-Roofline Drop (ft):</b> Sim East (red), Sim West (blue), Real Video Uniform Drop (green dashed)</span>
          <span class="small">Click chart to scrub both video &amp; 3D together</span>
        </div>
        <svg id="cmp-svg" viewBox="0 0 760 190" style="width:100%;height:190px;display:block;background:var(--card);border:1px solid var(--line);border-radius:6px;cursor:crosshair"></svg>
      </div>
    `;

    videoEl = document.getElementById("cmp-video");
    if (videoEl) videoEl.playbackRate = speed;

    const sel = document.getElementById("cmp-run-sel");
    Object.keys(DATA.keyframes || {}).forEach((rid) => {
      const opt = document.createElement("option");
      opt.value = rid;
      opt.textContent = RUN_LABELS[rid] || rid;
      sel.appendChild(opt);
    });
    if (DATA.keyframes[activeRunId]) sel.value = activeRunId;
    else if (sel.options.length) activeRunId = sel.options[0].value;

    sel.addEventListener("change", () => selectRun(sel.value, 0.0, false));
    document.getElementById("cmp-play-btn").addEventListener("click", togglePlay);
    document.getElementById("cmp-speed-sel").addEventListener("change", (e) => {
      speed = parseFloat(e.target.value) || 1.0;
      if (videoEl) videoEl.playbackRate = speed;
    });
    document.getElementById("cmp-slider").addEventListener("input", (e) => {
      pause();
      curRelT = parseFloat(e.target.value) || 0.0;
      renderSynced(true);
    });
    host.querySelectorAll("[data-cmpcam]").forEach((btn) => {
      btn.addEventListener("click", () => setCameraPreset(btn.getAttribute("data-cmpcam")));
    });
    const cmpResetBtn = document.getElementById("cmp-cam-reset");
    if (cmpResetBtn) cmpResetBtn.addEventListener("click", () => setCameraPreset("match"));
    const nbChk = document.getElementById("cmp-neighbors-chk");
    if (nbChk) {
      nbChk.addEventListener("change", () => {
        if (neighborsGroup) neighborsGroup.visible = nbChk.checked;
      });
    }
    host.querySelectorAll("[data-cmp-jump]").forEach((btn) => {
      btn.addEventListener("click", () => jumpMilestone(btn.getAttribute("data-cmp-jump")));
    });
    const texChk = document.getElementById("cmp-tex-chk");
    const texOp = document.getElementById("cmp-tex-op");
    const texVal = document.getElementById("cmp-tex-val");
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
    document.getElementById("cmp-svg").addEventListener("click", (e) => {
      const svg = e.currentTarget;
      const pt = svg.getBoundingClientRect();
      const b = simBounds(activeRunId);
      const frac = clamp(((e.clientX - pt.left) / pt.width * 760 - 54) / (760 - 72), 0, 1);
      pause();
      curRelT = b.relMin + frac * (b.relMax - b.relMin);
      renderSynced(true);
    });
  }

  function initThree() {
    const wrap = document.getElementById("cmp-canvas-wrap");
    wrap.style.background = "#cfe2f5";
    const w = Math.max(wrap.clientWidth, 320);
    const h = Math.max(wrap.clientHeight, Math.round(w * 2 / 3));
    scene = new THREE.Scene();

    camera = new THREE.PerspectiveCamera(21, w / h, 20, 400000);
    camera.up.set(0, 0, 1); // must be set BEFORE OrbitControls so +Z stays Up
    renderer = new THREE.WebGLRenderer({ antialias: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h);
    wrap.appendChild(renderer.domElement);

    controls = new THREE.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.08;
    controls.minPolarAngle = 0.04;
    controls.maxPolarAngle = Math.PI * 0.65;
    controls.minDistance = 400;
    controls.maxDistance = 42000;
    controls.addEventListener("start", () => { if (!settingPreset) setSimOrientVisible(false); });
    controls.addEventListener("change", () => { if (!settingPreset) setSimOrientVisible(false); });

    if (window.WTC_SCENE_ENV) {
      window.WTC_SCENE_ENV.apply(scene, {
        cx: CX, cy: CY, groundSize: 240000, gridSize: 10000, gridDivs: 20,
        skyRadius: 180000, footW: 4200, footD: 2100, roofZ: 7334, compassDist: 3600,
        showCompass: false, showRuler: false,
      });
      neighborsGroup = window.WTC_SCENE_ENV.addWtc7Neighbors(scene);
      const nbChk = document.getElementById("cmp-neighbors-chk");
      if (nbChk && neighborsGroup) neighborsGroup.visible = nbChk.checked;
      camFov = window.WTC_SCENE_ENV.addVideoCameraFov(scene);
      const texChk = document.getElementById("cmp-tex-chk");
      const texOp = document.getElementById("cmp-tex-op");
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

    setCameraPreset("match");

    const loop = (ts) => {
      requestAnimationFrame(loop);
      if (playing) {
        const dt = lastTs ? Math.min(0.05, (ts - lastTs) / 1000) : 0.016;
        lastTs = ts;
        const b = simBounds(activeRunId);
        const vTarget = b.vidAnchor + curRelT;
        const inVideoWindow = vTarget >= 0.0 && vTarget < VID_DUR - 0.06;
        if (inVideoWindow) {
          if (videoEl && !videoEl.paused && !videoEl.seeking && videoEl.readyState >= 2) {
            // Strictly slave 3D timeline to the playing video decoder clock (zero drift)
            curRelT = videoEl.currentTime - b.vidAnchor;
          } else if (videoEl && videoEl.paused && !playRequested && !videoEl.seeking && videoEl.readyState >= 1) {
            // Entered video window cleanly during playback — start video once
            startVideoPlay(vTarget);
          }
          // Otherwise buffering/seeking: hold curRelT fixed so 3D sim never runs ahead of video
        } else {
          if (videoEl && !videoEl.paused) {
            videoEl.pause();
            playRequested = false;
          }
          curRelT += dt * speed;
        }
        if (curRelT >= b.relMax) {
          curRelT = b.relMax;
          pause();
          renderSynced(true);
        } else {
          renderSynced(false);
        }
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
    host.querySelectorAll("[data-cmpcam]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-cmpcam") === preset);
    });
    camera.up.set(0, 0, 1);
    if (preset === "match") {
      // Exact CBS2 telephoto NNW calibration (~1,200 ft North-Northwest, az=32 deg, 21 deg FOV)
      camera.fov = 21;
      camera.updateProjectionMatrix();
      camera.position.set(-5513, 13054, 1600);
      controls.target.set(2268, 843, 6450);
    } else if (preset === "full") {
      camera.fov = 38;
      camera.updateProjectionMatrix();
      camera.position.set(-4800, 14800, 3600);
      controls.target.set(CX, CY, 3550);
    } else if (preset === "iso") {
      camera.fov = 38;
      camera.updateProjectionMatrix();
      camera.position.set(7600, 6200, 7400);
      controls.target.set(CX, CY, CZ);
    }
    const prevDamp = controls.enableDamping;
    settingPreset = true;
    controls.enableDamping = false;
    controls.update();
    controls.enableDamping = prevDamp;
    settingPreset = false;
    setSimOrientVisible(preset === "match");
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

  function renderSynced(seekVideo) {
    const b = simBounds(activeRunId);
    curRelT = clamp(curRelT, b.relMin, b.relMax);
    const slider = document.getElementById("cmp-slider");
    if (slider) {
      slider.min = b.relMin.toFixed(2);
      slider.max = b.relMax.toFixed(2);
      slider.value = curRelT.toFixed(2);
    }
    const sign = curRelT >= 0 ? "+" : "";
    const readout = document.getElementById("cmp-t-readout");
    if (readout) readout.textContent = `\u0394t = ${sign}${curRelT.toFixed(2)} s`;

    const tVidRaw = b.vidAnchor + curRelT;
    const tVid = clamp(tVidRaw, 0, VID_DUR);
    if (seekVideo && videoEl && videoEl.readyState >= 1) {
      if (Math.abs(videoEl.currentTime - tVid) > 0.025) {
        videoEl.currentTime = tVid;
      }
    }

    const tSimRaw = b.simAnchor + curRelT;
    const tSim = clamp(tSimRaw, 0, b.tMax);
    const kf = DATA.keyframes[activeRunId];
    const pts = kf ? interpPts(kf, tSim) : null;
    if (pts) {
      linePerim.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.perim_segs), 3));
      lineCore.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.core_segs), 3));
      lineCol79.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.col79_segs), 3));
      linePent.geometry.setAttribute("position", new THREE.BufferAttribute(buildBuf(pts, kf.pent_segs), 3));
      if (wtc7Facade) wtc7Facade.update(kf, pts);
    }

    updateHUDs(tVid, tVidRaw, tSim, tSimRaw, b, pts);
    drawChart(b);
  }

  function updateHUDs(tVid, tVidRaw, tSim, tSimRaw, b, pts) {
    const vHud = document.getElementById("cmp-vid-hud");
    if (vHud) {
      let vStage = "Facade Standing";
      if (tVid >= VID_GONE) vStage = "Behind Foreground Buildings (~240+ ft down)";
      else if (tVid >= VID_NW) vStage = "Full-Width Straight-Down Drop (<0.2 s E\u2013W lag)";
      else if (tVid >= VID_EP) vStage = "East Penthouse Falling / ~7 s Pause (Wall Intact)";
      let syncTag = "Frame-locked";
      if (tVidRaw > VID_DUR - 0.06) syncTag = "Clip ended (sim continues)";
      else if (playing) {
        syncTag = (videoEl && !videoEl.paused && !videoEl.seeking && videoEl.readyState >= 2)
          ? "Clock-locked 1:1"
          : "Buffering (sim held)";
      }
      const sign = curRelT >= 0 ? "+" : "";
      vHud.innerHTML = `Video: <b>${tVid.toFixed(2)} s</b> &middot; &Delta;t: <b>${sign}${curRelT.toFixed(2)} s</b> &middot; <span style="color:var(--muted)">${syncTag}</span><br>` +
        `Stage: <b style="color:var(--ok)">${vStage}</b>`;
    }

    const sHud = document.getElementById("cmp-sim-hud");
    if (sHud && pts) {
      const drops = simDropsAtPts(activeRunId, pts);
      const diff = drops.eastFt - drops.westFt;
      const ev = b.ev;
      let sStage = "Equilibrium";
      if (ev.G4 != null && tSim >= ev.G4) sStage = "Core Down (East Fallen Ahead of West)";
      else if (ev.G5 != null && tSim >= ev.G5) sStage = "East-to-West Peel (East Detached, West Resisting)";
      else if (ev.G2 != null && tSim >= ev.G2) sStage = "East Penthouse Dropping";
      else if (ev.G1 != null && tSim >= ev.G1) sStage = "Col 79 Buckled";
      const note = (tSimRaw < 0) ? " [pre-t=0]" : (tSimRaw > b.tMax ? " [sim stopped]" : "");
      sHud.innerHTML = `Sim (<code>${activeRunId}</code>): <b>${tSim.toFixed(2)} s</b>${note} &middot; ${sStage}<br>` +
        `East Roof Drop: <b style="color:var(--bad)">${drops.eastFt.toFixed(1)} ft</b> &middot; ` +
        `West Roof Drop: <b style="color:var(--accent)">${drops.westFt.toFixed(1)} ft</b> &middot; ` +
        `Lag: <b>${diff >= 0 ? "+" : ""}${diff.toFixed(1)} ft</b>`;
    }
  }

  function realVideoDropFt(tSinceNorth) {
    if (tSinceNorth <= 0) return 0;
    // Kinematical fit to NCSTAR 1-9 §12.5.3 & cbs2_west.mp4 (1.75 s ramp to 1g + free fall)
    const tRamp = 1.75, g = 32.17;
    if (tSinceNorth <= tRamp) {
      return (g / (6.0 * tRamp)) * tSinceNorth * tSinceNorth * tSinceNorth;
    }
    const yR = (g / (6.0 * tRamp)) * tRamp * tRamp * tRamp;
    const vR = 0.5 * g * tRamp;
    const dt = tSinceNorth - tRamp;
    return yR + vR * dt + 0.5 * g * dt * dt;
  }

  function drawChart(b) {
    const svg = document.getElementById("cmp-svg");
    const kf = DATA.keyframes[activeRunId];
    if (!svg || !kf) return;

    const eastPts = [], westPts = [];
    for (const fr of kf.frames) {
      const d = simDropsAtPts(activeRunId, fr.pts);
      const rel = fr.t - b.simAnchor;
      eastPts.push({ x: rel, y: d.eastFt });
      westPts.push({ x: rel, y: d.westFt });
    }
    const vidNorthRel = VID_NW - b.vidAnchor;
    const vidEndRel = Math.min(b.relMax, VID_GONE - b.vidAnchor + 0.3);
    const vidPts = [{ x: b.relMin, y: 0 }, { x: vidNorthRel, y: 0 }];
    for (let xr = Math.max(b.relMin, vidNorthRel + 0.15); xr <= vidEndRel; xr += 0.15) {
      vidPts.push({ x: xr, y: Math.min(280, realVideoDropFt(xr - vidNorthRel)) });
    }

    const W = 760, H = 190, L = 54, R = 18, T = 18, B = 30;
    const pw = W - L - R, ph = H - T - B;
    const yMax = 300;
    const sx = (r) => L + ((r - b.relMin) / Math.max(b.relMax - b.relMin, 1e-6)) * pw;
    const sy = (v) => T + (1 - clamp(v, 0, yMax) / yMax) * ph;

    let out = "";
    for (const yv of [0, 100, 200, 300]) {
      const yy = sy(yv);
      out += `<line x1="${L}" x2="${W - R}" y1="${yy.toFixed(1)}" y2="${yy.toFixed(1)}" stroke="var(--line)" stroke-width="1"/>`;
      out += `<text x="${L - 6}" y="${(yy + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="var(--muted)">${yv}</text>`;
    }
    for (let k = 0; k <= 6; k++) {
      const rv = b.relMin + (k / 6) * (b.relMax - b.relMin);
      const xx = sx(rv);
      out += `<text x="${xx.toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="10.5" fill="var(--muted)">${rv >= 0 ? "+" : ""}${rv.toFixed(1)}s</text>`;
    }
    const pathOf = (arr) => arr.map((p, i) => (i === 0 ? "M" : "L") + sx(p.x).toFixed(1) + "," + sy(p.y).toFixed(1)).join("");
    out += `<path d="${pathOf(eastPts)}" fill="none" stroke="var(--bad)" stroke-width="2.2"/>`;
    out += `<path d="${pathOf(westPts)}" fill="none" stroke="var(--accent)" stroke-width="2.2"/>`;
    out += `<path d="${pathOf(vidPts)}" fill="none" stroke="#22c55e" stroke-width="2.4" stroke-dasharray="6 4"/>`;

    const z0 = sx(0);
    if (z0 >= L && z0 <= W - R) {
      out += `<line x1="${z0.toFixed(1)}" x2="${z0.toFixed(1)}" y1="${T}" y2="${T + ph}" stroke="var(--muted)" stroke-width="1" stroke-dasharray="3 3"/>`;
    }
    const cx = sx(curRelT);
    out += `<line x1="${cx.toFixed(1)}" x2="${cx.toFixed(1)}" y1="${T}" y2="${T + ph}" stroke="var(--fg)" stroke-width="1.6"/>`;
    out += `<text x="${L + 6}" y="${T + 11}" font-size="10.5" font-weight="600" fill="var(--fg)">Roof drop (ft) &mdash; East Sim (red) drops 400+ ft while West Sim (blue) holds, vs. Real Video flat across both (green dashed)</text>`;
    svg.innerHTML = out;
  }

  function updatePlayBtn() {
    const btn = document.getElementById("cmp-play-btn");
    if (btn) btn.innerHTML = playing ? "&#10074;&#10074; Pause Synced" : "&#9654; Play Synced";
  }

  function startVideoPlay(targetTime) {
    if (!videoEl || playRequested) return;
    playRequested = true;
    try {
      if (videoEl.readyState >= 1 && Math.abs(videoEl.currentTime - targetTime) > 0.03) {
        videoEl.currentTime = targetTime;
      }
      videoEl.playbackRate = speed;
      const p = videoEl.play();
      if (p && typeof p.then === "function") {
        p.then(() => {
          playRequested = false;
          if (!playing && !videoEl.paused) videoEl.pause();
        }).catch(() => { playRequested = false; });
      } else {
        playRequested = false;
      }
    } catch (e) {
      playRequested = false;
    }
  }

  function pause() {
    playing = false;
    playRequested = false;
    if (videoEl && !videoEl.paused) videoEl.pause();
    updatePlayBtn();
  }

  function togglePlay() {
    const b = simBounds(activeRunId);
    if (!playing) {
      if (curRelT >= b.relMax - 0.08) curRelT = b.relMin;
      playing = true;
      updatePlayBtn();
      const vTarget = b.vidAnchor + curRelT;
      if (vTarget >= 0.0 && vTarget < VID_DUR - 0.06) {
        startVideoPlay(vTarget);
      }
    } else {
      pause();
    }
  }

  function selectRun(runId, relT = 0.0, autoPlay = false) {
    if (!DATA.keyframes[runId]) return;
    activeRunId = runId;
    const sel = document.getElementById("cmp-run-sel");
    if (sel) sel.value = runId;
    pause();
    curRelT = relT;
    renderSynced(true);
    if (autoPlay) togglePlay();
  }

  function jumpMilestone(which) {
    host.querySelectorAll("[data-cmp-jump]").forEach((b) => {
      b.classList.toggle("active", b.getAttribute("data-cmp-jump") === which);
    });
    pause();
    if (which === "ep") curRelT = 0.0;
    else if (which === "peel") curRelT = 2.5;
    else if (which === "north") curRelT = 7.0;
    else if (which === "mid") curRelT = 9.5;
    renderSynced(true);
  }

  function resize() {
    const wrap = document.getElementById("cmp-canvas-wrap");
    if (!wrap || !renderer || !camera || wrap.clientWidth < 50) return;
    const w = wrap.clientWidth;
    const h = Math.max(wrap.clientHeight, Math.round(w * 2 / 3));
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h);
  }

  buildUI();
  initThree();
  if (videoEl) {
    const syncInitial = () => {
      if (!playing) {
        const b = simBounds(activeRunId);
        const tVid = clamp(b.vidAnchor + curRelT, 0, VID_DUR);
        if (videoEl.readyState >= 1 && Math.abs(videoEl.currentTime - tVid) > 0.025) {
          videoEl.currentTime = tVid;
        }
      } else {
        const b = simBounds(activeRunId);
        const vTarget = b.vidAnchor + curRelT;
        if (vTarget >= 0.0 && vTarget < VID_DUR - 0.06 && videoEl.paused && !playRequested) {
          startVideoPlay(vTarget);
        }
      }
    };
    videoEl.addEventListener("loadedmetadata", syncInitial);
    videoEl.addEventListener("loadeddata", syncInitial);
    videoEl.addEventListener("canplay", syncInitial);
    videoEl.addEventListener("seeked", () => renderSynced(false));
    videoEl.addEventListener("ended", () => { playRequested = false; });
  }
  selectRun(activeRunId, 0.0, false);

  window.WTC7_CMP_VIEWER = { resize, pause, selectRun };
})();

