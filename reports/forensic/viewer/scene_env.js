// Shared Z-up daylight sky, street-level ground plaza, compass markers, and height scale
// for WTC 1, WTC 2, and WTC 7 Three.js collapse viewers.
(function () {
  "use strict";

  function makeSkyTexture() {
    const c = document.createElement("canvas");
    c.width = 4;
    c.height = 256;
    const g = c.getContext("2d");
    const grad = g.createLinearGradient(0, 0, 0, 256);
    grad.addColorStop(0.00, "#6fa8df"); // zenith sky blue
    grad.addColorStop(0.36, "#bfd9f2"); // mid sky
    grad.addColorStop(0.49, "#e4eef7"); // bright horizon
    grad.addColorStop(0.51, "#cfd9e4"); // ground horizon transition
    grad.addColorStop(1.00, "#9aa8b8"); // below ground
    g.fillStyle = grad;
    g.fillRect(0, 0, 4, 256);
    const tex = new THREE.CanvasTexture(c);
    tex.needsUpdate = true;
    return tex;
  }

  function makeBadgeSprite(text, scaleW, scaleH, fg, bg, opacity) {
    const c = document.createElement("canvas");
    c.width = 256;
    c.height = 80;
    const g = c.getContext("2d");
    g.fillStyle = bg || "rgba(255,255,255,0.88)";
    g.strokeStyle = "rgba(51,65,85,0.45)";
    g.lineWidth = 4;
    const r = 16;
    g.beginPath();
    g.moveTo(r, 4);
    g.lineTo(252 - r, 4);
    g.quadraticCurveTo(252, 4, 252, 4 + r);
    g.lineTo(252, 76 - r);
    g.quadraticCurveTo(252, 76, 252 - r, 76);
    g.lineTo(4 + r, 76);
    g.quadraticCurveTo(4, 76, 4, 76 - r);
    g.lineTo(4, 4 + r);
    g.quadraticCurveTo(4, 4, 4 + r, 4);
    g.closePath();
    g.fill();
    g.stroke();

    g.fillStyle = fg || "#0f172a";
    g.font = "bold 36px system-ui, -apple-system, sans-serif";
    g.textAlign = "center";
    g.textBaseline = "middle";
    g.fillText(text, 128, 42, 232);

    const tex = new THREE.CanvasTexture(c);
    tex.needsUpdate = true;
    const mat = new THREE.SpriteMaterial({
      map: tex,
      transparent: true,
      opacity: opacity != null ? opacity : 1,
      depthWrite: false,
    });
    const sp = new THREE.Sprite(mat);
    sp.scale.set(scaleW, scaleH, 1);
    return sp;
  }

  function apply(scene, opts) {
    const cx = opts.cx || 0;
    const cy = opts.cy || 0;
    const groundSize = opts.groundSize || 240000;
    const gridSize = opts.gridSize || 10000;
    const gridDivs = opts.gridDivs || 20;
    const skyRadius = opts.skyRadius || 180000;
    const footW = opts.footW || 4200;
    const footD = opts.footD || 2100;
    const roofZ = opts.roofZ || 7334;
    const compassDist = opts.compassDist || 3600;
    const showCompass = opts.showCompass !== false;
    const showRuler = opts.showRuler !== false;

    scene.background = new THREE.Color(0xdbe8f5);
    scene.fog = new THREE.Fog(0xdbe8f5, skyRadius * 0.65, skyRadius * 1.05);

    // Sky dome oriented with poles along +Z / -Z so horizon sits cleanly at z = 0
    const skyGeo = new THREE.SphereGeometry(skyRadius, 24, 16);
    const skyMat = new THREE.MeshBasicMaterial({
      map: makeSkyTexture(),
      side: THREE.BackSide,
      depthWrite: false,
      fog: false,
    });
    const skyDome = new THREE.Mesh(skyGeo, skyMat);
    skyDome.rotation.x = Math.PI / 2;
    skyDome.position.set(cx, cy, 0);
    scene.add(skyDome);

    // Solid street-level concrete ground plane at z = -6
    const groundGeo = new THREE.PlaneGeometry(groundSize, groundSize);
    const groundMat = new THREE.MeshBasicMaterial({ color: 0xcbd5e1, side: THREE.DoubleSide });
    const groundMesh = new THREE.Mesh(groundGeo, groundMat);
    groundMesh.position.set(cx, cy, -6);
    scene.add(groundMesh);

    // Building plaza / footprint pad at z = -2.5
    const padGeo = new THREE.PlaneGeometry(footW, footD);
    const padMat = new THREE.MeshBasicMaterial({ color: 0x94a3b8, side: THREE.DoubleSide });
    const padMesh = new THREE.Mesh(padGeo, padMat);
    padMesh.position.set(cx, cy, -2.5);
    scene.add(padMesh);

    // Crisp ground grid at z = 0
    const grid = new THREE.GridHelper(gridSize, gridDivs, 0x64748b, 0x94a3b8);
    grid.rotation.x = Math.PI / 2;
    grid.position.set(cx, cy, 0);
    scene.add(grid);

    // Ground compass markers (Sprites always stay upright & legible)
    const cw = Math.round(gridSize * 0.13);
    const ch = Math.round(cw * 0.3125);
    if (showCompass) {
      const dirs = [
        ["NORTH", cx, cy + compassDist],
        ["SOUTH", cx, cy - compassDist],
        ["EAST", cx + compassDist, cy],
        ["WEST", cx - compassDist, cy],
      ];
      for (const [lbl, x, y] of dirs) {
        const sp = makeBadgeSprite(lbl, cw, ch, "#0f172a", "rgba(255,255,255,0.88)");
        sp.position.set(x, y, ch * 0.65);
        scene.add(sp);
      }
    }

    // Vertical height ruler alongside west edge of the building footprint
    if (showRuler) {
      const rx = cx - Math.max(footW * 0.72, 1900);
      const ry = cy;
      const tick = Math.round(roofZ * 0.03);
      const midZ = Math.round(roofZ * 0.5);
      const rPos = new Float32Array([
        rx, ry, 0, rx, ry, roofZ,
        rx, ry, 0, rx + tick, ry, 0,
        rx, ry, midZ, rx + tick, ry, midZ,
        rx, ry, roofZ, rx + tick, ry, roofZ,
      ]);
      const rGeo = new THREE.BufferGeometry();
      rGeo.setAttribute("position", new THREE.BufferAttribute(rPos, 3));
      scene.add(new THREE.LineSegments(rGeo, new THREE.LineBasicMaterial({ color: 0x475569 })));

      const lw = Math.round(cw * 1.15);
      const lh = Math.round(lw * 0.3125);
      const roofFt = Math.round(roofZ / 12);
      const midFt = Math.round(midZ / 12);
      const heightBadges = [
        ["0 ft (Street)", 0],
        [`${midFt} ft`, midZ],
        [`${roofFt} ft (Roof)`, roofZ],
      ];
      for (const [txt, zz] of heightBadges) {
        const sp = makeBadgeSprite(txt, lw, lh, "#1e293b", "rgba(241,245,249,0.92)");
        sp.position.set(rx - lw * 0.55, ry, Math.max(lh * 0.6, zz));
        scene.add(sp);
      }
    }

    return { skyDome, groundMesh, padMesh, grid };
  }

  function addWtc7Neighbors(scene) {
    const grp = new THREE.Group();
    const specs = [
      // Building 1: BMCC 199 Chambers St wing (foreground left along camera sightline)
      { x0: -3300, x1: -2100, y0: 6600, y1: 11800, h: 2700, fill: 0xd6cbb8, fillOp: 0.28, edge: 0x64748b },
      // Building 2: Stepped white building NW across Barclay St (foreground right-center)
      { x0: -1400, x1: -750, y0: 3000, y1: 4700, h: 3750, fill: 0xe2e8f0, fillOp: 0.30, edge: 0x475569 },
      { x0: -2100, x1: -1400, y0: 3000, y1: 4700, h: 4120, fill: 0xe2e8f0, fillOp: 0.30, edge: 0x475569 },
    ];
    for (const s of specs) {
      const geo = new THREE.BoxGeometry(s.x1 - s.x0, s.y1 - s.y0, s.h);
      const fillMat = new THREE.MeshBasicMaterial({
        color: s.fill,
        transparent: true,
        opacity: s.fillOp,
        depthWrite: false,
        side: THREE.DoubleSide,
      });
      const mesh = new THREE.Mesh(geo, fillMat);
      mesh.position.set(0.5 * (s.x0 + s.x1), 0.5 * (s.y0 + s.y1), 0.5 * s.h);
      const edges = new THREE.LineSegments(
        new THREE.EdgesGeometry(geo),
        new THREE.LineBasicMaterial({ color: s.edge, transparent: true, opacity: 0.55 })
      );
      edges.position.copy(mesh.position);
      grp.add(mesh, edges);
    }
    scene.add(grp);
    return grp;
  }

  function addVideoCameraFov(scene, opts = {}) {
    const pos = opts.pos || [-5513, 13054, 1600];
    const target = opts.target || [2268, 843, 6450];
    const fovDeg = opts.fovDeg != null ? opts.fovDeg : 21;
    const aspect = opts.aspect != null ? opts.aspect : 1.5;
    const length = opts.length != null ? opts.length : 14500;
    const margin = opts.margin != null ? opts.margin : 1200;
    const minApexDist = opts.minApexDist != null ? opts.minApexDist : 1600;
    const label = opts.label || "CBS2 Camera (21° FOV)";

    const origin = new THREE.Vector3(pos[0], pos[1], pos[2]);
    const aim = new THREE.Vector3(target[0], target[1], target[2]);
    const fwd = aim.clone().sub(origin).normalize();
    const worldUp = new THREE.Vector3(0, 0, 1);
    const right = new THREE.Vector3().crossVectors(fwd, worldUp).normalize();
    const camUp = new THREE.Vector3().crossVectors(right, fwd).normalize();

    const grp = new THREE.Group();
    grp.name = "videoCameraFov";

    const basisMat = new THREE.Matrix4().makeBasis(right, camUp, fwd.clone().negate());

    // Camera housing placed slightly behind apex along -fwd
    const body = new THREE.Mesh(
      new THREE.BoxGeometry(360, 260, 240),
      new THREE.MeshBasicMaterial({ color: 0x334155, transparent: true, opacity: 0.60 })
    );
    body.position.copy(origin).addScaledVector(fwd, -180);
    body.quaternion.setFromRotationMatrix(basisMat);
    grp.add(body);

    // Telephoto lens barrel aligned along +fwd (CylinderGeometry defaults to +Y)
    const lens = new THREE.Mesh(
      new THREE.CylinderGeometry(75, 95, 320, 16),
      new THREE.MeshBasicMaterial({ color: 0x475569, transparent: true, opacity: 0.60 })
    );
    lens.position.copy(origin).addScaledVector(fwd, 100);
    lens.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), fwd);
    grp.add(lens);

    // Vertical elevation mast from street level (z=0) up to camera apex
    const mastGeo = new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(origin.x, origin.y, 0),
      origin.clone(),
    ]);
    grp.add(new THREE.Line(
      mastGeo,
      new THREE.LineBasicMaterial({ color: 0xb45309, transparent: true, opacity: 0.25 })
    ));

    // Amber badge above camera rig
    const badge = makeBadgeSprite(label, 1400, 438, "#92400e", "rgba(254,243,199,0.72)", 0.72);
    badge.position.copy(origin).add(new THREE.Vector3(0, 0, 460));
    grp.add(badge);

    // Frustum pyramid corners at mid (0.5 * length) and far (length)
    const tanHalfV = Math.tan(((fovDeg * Math.PI) / 180) * 0.5);
    const tanHalfH = tanHalfV * aspect;

    function cornerAt(dist, sx, sy) {
      return origin.clone()
        .addScaledVector(fwd, dist)
        .addScaledVector(right, sx * dist * tanHalfH)
        .addScaledVector(camUp, sy * dist * tanHalfV);
    }

    const farTL = cornerAt(length, -1, 1);
    const farTR = cornerAt(length, 1, 1);
    const farBR = cornerAt(length, 1, -1);
    const farBL = cornerAt(length, -1, -1);

    const midDist = length * 0.5;
    const midTL = cornerAt(midDist, -1, 1);
    const midTR = cornerAt(midDist, 1, 1);
    const midBR = cornerAt(midDist, 1, -1);
    const midBL = cornerAt(midDist, -1, -1);

    const wirePts = [
      // 4 rays from apex
      origin, farTL,
      origin, farTR,
      origin, farBR,
      origin, farBL,
      // far rectangle
      farTL, farTR, farTR, farBR, farBR, farBL, farBL, farTL,
      // mid rectangle
      midTL, midTR, midTR, midBR, midBR, midBL, midBL, midTL,
    ];
    const wireGeo = new THREE.BufferGeometry().setFromPoints(wirePts);
    grp.add(new THREE.LineSegments(
      wireGeo,
      new THREE.LineBasicMaterial({ color: 0xd97706, transparent: true, opacity: 0.28 })
    ));

    // 4 translucent frustum side triangles
    const sideVerts = new Float32Array([
      origin.x, origin.y, origin.z, farTL.x, farTL.y, farTL.z, farTR.x, farTR.y, farTR.z,
      origin.x, origin.y, origin.z, farTR.x, farTR.y, farTR.z, farBR.x, farBR.y, farBR.z,
      origin.x, origin.y, origin.z, farBR.x, farBR.y, farBR.z, farBL.x, farBL.y, farBL.z,
      origin.x, origin.y, origin.z, farBL.x, farBL.y, farBL.z, farTL.x, farTL.y, farTL.z,
    ]);
    const sideGeo = new THREE.BufferGeometry();
    sideGeo.setAttribute("position", new THREE.BufferAttribute(sideVerts, 3));
    grp.add(new THREE.Mesh(
      sideGeo,
      new THREE.MeshBasicMaterial({
        color: 0xf59e0b,
        transparent: true,
        opacity: 0.025,
        depthWrite: false,
        side: THREE.DoubleSide,
      })
    ));

    scene.add(grp);

    const rel = new THREE.Vector3();
    function updateVisibility(threeCam) {
      if (!threeCam || !threeCam.position) return;
      rel.copy(threeCam.position).sub(origin);
      const distToApex = rel.length();
      const w = rel.dot(fwd);
      const u = rel.dot(right);
      const v = rel.dot(camUp);
      const insideFrustum =
        w > -200 &&
        w < length + margin &&
        Math.abs(u) < Math.max(margin, w * tanHalfH + margin) &&
        Math.abs(v) < Math.max(margin, w * tanHalfV + margin);
      grp.visible = !(distToApex < minApexDist || insideFrustum);
    }

    return { group: grp, updateVisibility };
  }

  window.WTC_SCENE_ENV = { apply, addWtc7Neighbors, addVideoCameraFov };
})();

