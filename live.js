// Real-time D2Q9 lattice Boltzmann wake with smoke-wire dye, drawn to a canvas.
// Geometry matches the offline render (scaled by 0.4), so the precomputed
// sensitivity layer lines up with the body.
(function () {
  const NX = 320, NY = 180, N = NX * NY;
  const U = 0.1, D = 17.6, Re = 110;
  const nu = U * D / Re, om = 1 / (3 * nu + 0.5);
  const XC = 68, YC = NY / 2 + 0.2;
  const cx = [0, 1, 0, -1, 0, 1, -1, -1, 1], cy = [0, 0, 1, 0, -1, 1, 1, -1, -1];
  const opp = [0, 3, 4, 1, 2, 7, 8, 5, 6];
  const w = [4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36];
  const PTS = [[2.4, -30 / 44], [2.4, 28 / 44], [4.6, -40 / 44], [4.6, 44 / 44], [7.5, 4 / 44]]
    .map(([a, b]) => [XC + a * D, YC + b * D]);

  let f = new Float32Array(9 * N), g = new Float32Array(9 * N);
  const ux = new Float32Array(N), uy = new Float32Array(N), solid = new Uint8Array(N);
  for (let y = 0; y < NY; y++) for (let x = 0; x < NX; x++) {
    const k = y * NX + x, dx = x - XC, dy = y - YC;
    if (dx * dx + dy * dy <= D * D / 4) solid[k] = 1;
    const u0 = U, v0 = 0.02 * U * Math.sin(2 * Math.PI * x / NX);
    for (let i = 0; i < 9; i++) {
      const cu = 3 * (cx[i] * u0 + cy[i] * v0), uu = 1.5 * (u0 * u0 + v0 * v0);
      f[i * N + k] = w[i] * (1 + cu + 0.5 * cu * cu - uu);
    }
  }

  // precomputed pull-source index per direction; -1 means bounce-back
  const src = new Int32Array(9 * N);
  for (let y = 0; y < NY; y++) for (let x = 0; x < NX; x++) {
    const k = y * NX + x;
    for (let i = 0; i < 9; i++) {
      let xs = x - cx[i]; if (xs < 0) xs = 0; else if (xs >= NX) xs = NX - 1;
      const ks = ((y - cy[i] + NY) % NY) * NX + xs;
      src[i * N + k] = solid[ks] ? -1 : ks;
    }
  }
  const W0 = 4 / 9, W1 = 1 / 9, W2 = 1 / 36;
  function step() {
    for (let k = 0; k < N; k++) {
      const s0 = src[k], s1 = src[N + k], s2 = src[2 * N + k], s3 = src[3 * N + k], s4 = src[4 * N + k],
        s5 = src[5 * N + k], s6 = src[6 * N + k], s7 = src[7 * N + k], s8 = src[8 * N + k];
      const f0 = s0 < 0 ? f[k] : f[s0];
      const f1 = s1 < 0 ? f[3 * N + k] : f[N + s1];
      const f2 = s2 < 0 ? f[4 * N + k] : f[2 * N + s2];
      const f3 = s3 < 0 ? f[N + k] : f[3 * N + s3];
      const f4 = s4 < 0 ? f[2 * N + k] : f[4 * N + s4];
      const f5 = s5 < 0 ? f[7 * N + k] : f[5 * N + s5];
      const f6 = s6 < 0 ? f[8 * N + k] : f[6 * N + s6];
      const f7 = s7 < 0 ? f[5 * N + k] : f[7 * N + s7];
      const f8 = s8 < 0 ? f[6 * N + k] : f[8 * N + s8];
      if (solid[k]) {
        g[k] = f0; g[N + k] = f1; g[2 * N + k] = f2; g[3 * N + k] = f3; g[4 * N + k] = f4;
        g[5 * N + k] = f5; g[6 * N + k] = f6; g[7 * N + k] = f7; g[8 * N + k] = f8;
        ux[k] = 0; uy[k] = 0; continue;
      }
      let rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
      let u = (f1 - f3 + f5 - f6 - f7 + f8) / rho, v = (f2 - f4 + f5 + f6 - f7 - f8) / rho;
      const inlet = (k % NX) === 0;
      if (inlet) { u = U; v = 0; rho = 1; }
      const uu = 1.5 * (u * u + v * v), r0 = W0 * rho, r1 = W1 * rho, r2 = W2 * rho;
      const a = inlet ? 1 : om;
      const e0 = r0 * (1 - uu);
      let cu = 3 * u; const e1 = r1 * (1 + cu + 0.5 * cu * cu - uu), e3 = r1 * (1 - cu + 0.5 * cu * cu - uu);
      cu = 3 * v; const e2 = r1 * (1 + cu + 0.5 * cu * cu - uu), e4 = r1 * (1 - cu + 0.5 * cu * cu - uu);
      cu = 3 * (u + v); const e5 = r2 * (1 + cu + 0.5 * cu * cu - uu), e7 = r2 * (1 - cu + 0.5 * cu * cu - uu);
      cu = 3 * (v - u); const e6 = r2 * (1 + cu + 0.5 * cu * cu - uu), e8 = r2 * (1 - cu + 0.5 * cu * cu - uu);
      g[k] = f0 + a * (e0 - f0); g[N + k] = f1 + a * (e1 - f1); g[2 * N + k] = f2 + a * (e2 - f2);
      g[3 * N + k] = f3 + a * (e3 - f3); g[4 * N + k] = f4 + a * (e4 - f4); g[5 * N + k] = f5 + a * (e5 - f5);
      g[6 * N + k] = f6 + a * (e6 - f6); g[7 * N + k] = f7 + a * (e7 - f7); g[8 * N + k] = f8 + a * (e8 - f8);
      ux[k] = u; uy[k] = v;
    }
    for (let y = 0; y < NY; y++) for (let i = 0; i < 9; i++) g[i * N + y * NX + NX - 1] = g[i * N + y * NX + NX - 2];
    const t = f; f = g; g = t;
  }

  // dye on a 2x grid
  const DX = 2 * NX, DY = 2 * NY, ND = DX * DY;
  let c = new Float32Array(ND), c2 = new Float32Array(ND);
  const RX0 = 22, PER = 5.6;
  function advectDye(dt) {
    for (let j = 0; j < DY; j++) for (let i = 0; i < DX; i++) {
      const X = (i + 0.5) / 2 - 0.5, Y = (j + 0.5) / 2 - 0.5;
      let x0 = Math.floor(X), y0 = Math.floor(Y), fx = X - x0, fy = Y - y0;
      if (x0 < 0) { x0 = 0; fx = 0; } if (x0 >= NX - 1) { x0 = NX - 2; fx = 1; }
      if (y0 < 0) { y0 = 0; fy = 0; } if (y0 >= NY - 1) { y0 = NY - 2; fy = 1; }
      const k = y0 * NX + x0;
      const u = (1 - fx) * (1 - fy) * ux[k] + fx * (1 - fy) * ux[k + 1] + (1 - fx) * fy * ux[k + NX] + fx * fy * ux[k + NX + 1];
      const v = (1 - fx) * (1 - fy) * uy[k] + fx * (1 - fy) * uy[k + 1] + (1 - fx) * fy * uy[k + NX] + fx * fy * uy[k + NX + 1];
      let sx = i - 2 * u * dt, sy = j - 2 * v * dt;
      let a0 = Math.floor(sx), b0 = Math.floor(sy), gx = sx - a0, gy = sy - b0;
      if (a0 < 0) { a0 = 0; gx = 0; } if (a0 >= DX - 1) { a0 = DX - 2; gx = 1; }
      if (b0 < 0) { b0 = 0; gy = 0; } if (b0 >= DY - 1) { b0 = DY - 2; gy = 1; }
      const q = b0 * DX + a0;
      let val = (1 - gx) * (1 - gy) * c[q] + gx * (1 - gy) * c[q + 1] + (1 - gx) * gy * c[q + DX] + gx * gy * c[q + DX + 1];
      if (solid[Math.min(NY - 1, Math.round(Y)) * NX + Math.min(NX - 1, Math.round(X))]) val = 0;
      if (i >= RX0 && i <= RX0 + 1) {
        const yy = (j - 2 * YC) / PER, fr = yy - Math.floor(yy);
        if (Math.abs(yy) < 11.5 && (fr < 0.16 || fr > 0.84)) val = 1;
      }
      c2[j * DX + i] = val;
    }
    const t = c; c = c2; c2 = t;
  }

  const canvas = document.getElementById('live-canvas');
  const ctx = canvas.getContext('2d');
  const dyeCanvas = document.createElement('canvas');
  dyeCanvas.width = DX; dyeCanvas.height = DY;
  const dctx = dyeCanvas.getContext('2d');
  const img = dctx.createImageData(DX, DY);
  const sensImg = new Image();
  sensImg.src = 'sens_layer.png';

  function drawDye() {
    const px = img.data;
    for (let j = 0; j < DY; j++) for (let i = 0; i < DX; i++) {
      const q = j * DX + i;
      const smoke = Math.min(1, c[q] / 0.32);
      const gxx = i > 0 && i < DX - 1 ? c[q + 1] - c[q - 1] : 0;
      const gyy = j > 0 && j < DY - 1 ? c[q + DX] - c[q - DX] : 0;
      const edge = Math.min(1, Math.sqrt(gxx * gxx + gyy * gyy) / 0.09);
      const fade = Math.min(1, Math.max(0, (i / DX - 0.035) / 0.06));
      let a = (0.26 * smoke + 0.5 * edge) * fade * fade * (3 - 2 * fade);
      a = 1 - Math.exp(-1.25 * a);
      const p = 4 * q;
      px[p] = 205; px[p + 1] = 222; px[p + 2] = 236; px[p + 3] = a * 255;
    }
    dctx.putImageData(img, 0, 0);
  }

  function draw(t) {
    const W = canvas.width, H = canvas.height, s = W / NX;
    ctx.clearRect(0, 0, W, H);
    ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(dyeCanvas, 0, 0, W, H);
    if (sensImg.complete) {
      ctx.globalCompositeOperation = 'lighter';
      ctx.globalAlpha = 0.85 + 0.15 * Math.sin(t / 1300);
      ctx.drawImage(sensImg, 0, 0, W, H);
      ctx.globalAlpha = 1; ctx.globalCompositeOperation = 'source-over';
    }
    ctx.beginPath(); ctx.arc(XC * s, YC * s, D / 2 * s, 0, 2 * Math.PI);
    ctx.fillStyle = '#090b0e'; ctx.fill();
    ctx.lineWidth = Math.max(1, s * 0.18); ctx.strokeStyle = 'rgba(110,128,150,0.9)'; ctx.stroke();
    for (const [x, y] of PTS) {
      const gr = ctx.createRadialGradient(x * s, y * s, 0, x * s, y * s, 6 * s);
      gr.addColorStop(0, 'rgba(255,255,255,0.35)'); gr.addColorStop(1, 'rgba(255,255,255,0)');
      ctx.fillStyle = gr; ctx.fillRect(x * s - 6 * s, y * s - 6 * s, 12 * s, 12 * s);
      ctx.beginPath(); ctx.arc(x * s, y * s, 1.8 * s, 0, 2 * Math.PI);
      ctx.lineWidth = Math.max(1, s * 0.16); ctx.strokeStyle = 'rgba(240,240,240,0.95)'; ctx.stroke();
      ctx.beginPath(); ctx.arc(x * s, y * s, Math.max(1.5, 0.45 * s), 0, 2 * Math.PI);
      ctx.fillStyle = '#fff'; ctx.fill();
    }
  }

  function resize() {
    const r = canvas.getBoundingClientRect(), dpr = Math.min(2, window.devicePixelRatio || 1);
    canvas.width = Math.round(r.width * dpr); canvas.height = Math.round(r.width * dpr * NY / NX);
  }
  window.addEventListener('resize', resize);

  // warm up in chunks so the page stays responsive, then fade the canvas in
  let warm = 0; const WARM = 5200, DYE_FROM = 1600;
  function warmChunk() {
    const end = Math.min(WARM, warm + 200);
    for (; warm < end; warm++) { step(); if (warm >= DYE_FROM && warm % 4 === 0) advectDye(4); }
    if (warm < WARM) { setTimeout(warmChunk, 0); return; }
    resize(); drawDye(); canvas.classList.add('ready');
    let last = performance.now(), acc = 0;
    function frame(now) {
      for (let n = 0; n < 5; n++) step();
      advectDye(5);
      drawDye(); draw(now);
      requestAnimationFrame(frame);
    }
    requestAnimationFrame(frame);
  }
  function setState(buf) {
    const q = new Uint16Array(buf, 0, 3 * N), d = new Uint8Array(buf, 6 * N, ND);
    for (let k = 0; k < N; k++) {
      const rho = 0.9 + 0.2 * q[k] / 65535, u = (q[N + k] / 65535 - 0.5) * 0.5, v = (q[2 * N + k] / 65535 - 0.5) * 0.5;
      const uu = 1.5 * (u * u + v * v);
      for (let i = 0; i < 9; i++) {
        const cu = 3 * (cx[i] * u + cy[i] * v);
        f[i * N + k] = w[i] * rho * (1 + cu + 0.5 * cu * cu - uu);
      }
    }
    for (let q2 = 0; q2 < ND; q2++) c[q2] = d[q2] / 255;
    warm = WARM - 300;   // a short settle from the equilibrium start
  }
  window.exportLiveState = function () {
    const buf = new ArrayBuffer(6 * N + ND), q = new Uint16Array(buf, 0, 3 * N), d = new Uint8Array(buf, 6 * N, ND);
    for (let k = 0; k < N; k++) {
      let rho = 0; for (let i = 0; i < 9; i++) rho += f[i * N + k];
      q[k] = Math.round(Math.min(1, Math.max(0, (rho - 0.9) / 0.2)) * 65535);
      q[N + k] = Math.round(Math.min(1, Math.max(0, ux[k] / 0.5 + 0.5)) * 65535);
      q[2 * N + k] = Math.round(Math.min(1, Math.max(0, uy[k] / 0.5 + 0.5)) * 65535);
    }
    for (let q2 = 0; q2 < ND; q2++) d[q2] = Math.round(Math.min(1, c[q2]) * 255);
    return buf;
  };
  window.startLiveHero = function () {
    if (warmChunk.started) return; warmChunk.started = true;
    // the start state is packed into the RGB channels of an opaque PNG
    const im = new Image();
    im.onload = () => {
      let buf = null;
      try {
        const cv = document.createElement('canvas'); cv.width = im.width; cv.height = im.height;
        const cx2 = cv.getContext('2d', { willReadFrequently: true }); cx2.drawImage(im, 0, 0);
        const px = cx2.getImageData(0, 0, im.width, im.height).data, bytes = new Uint8Array(6 * N + ND);
        for (let p = 0, b = 0; b < bytes.length; p += 4) { bytes[b++] = px[p]; if (b < bytes.length) bytes[b++] = px[p + 1]; if (b < bytes.length) bytes[b++] = px[p + 2]; }
        buf = bytes.buffer;
      } catch (e) { buf = null; }
      if (buf) setState(buf);
      warmChunk();
    };
    im.onerror = () => warmChunk();
    im.src = 'live_state.png';
  };
})();
