// Astronomy engine: planetary positions (Schlyter's method with perturbations), Placidus houses.
(function (root) {
  const RAD = Math.PI / 180, DEG = 180 / Math.PI;
  const norm = a => ((a % 360) + 360) % 360;
  const sin = a => Math.sin(a * RAD), cos = a => Math.cos(a * RAD), tan = a => Math.tan(a * RAD);
  const atan2 = (y, x) => Math.atan2(y, x) * DEG;

  function julianDay(y, m, d, hourUT) {
    if (m <= 2) { y -= 1; m += 12; }
    const A = Math.floor(y / 100), B = 2 - A + Math.floor(A / 4);
    return Math.floor(365.25 * (y + 4716)) + Math.floor(30.6001 * (m + 1)) + d + B - 1524.5 + hourUT / 24;
  }
  // ΔT approximation (seconds), Espenak & Meeus polynomials (coarse)
  function deltaT(year) {
    const t = year - 2000;
    if (year < 1941) return 29.07 + 0.407 * (year - 1920);
    if (year < 1961) { const u = year - 1950; return 29.07 + 0.407 * u - u * u / 233 + u * u * u / 2547; }
    if (year < 1986) { const u = year - 1975; return 45.45 + 1.067 * u - u * u / 260 - u * u * u / 718; }
    if (year < 2005) { const u = year - 2000; return 63.86 + 0.3345 * u - 0.060374 * u * u + 0.0017275 * u ** 3; }
    if (year < 2050) return 62.92 + 0.32217 * t + 0.005589 * t * t;
    return 93 + 0.5 * (year - 2050);
  }

  function kepler(M, e) {
    let E = M + e * DEG * sin(M) * (1 + e * cos(M));
    for (let i = 0; i < 20; i++) {
      const dE = (E - e * DEG * sin(E) - M) / (1 - e * cos(E));
      E -= dE;
      if (Math.abs(dE) < 1e-7) break;
    }
    return E;
  }

  function elements(name, d) {
    switch (name) {
      case 'sun': return { N: 0, i: 0, w: 282.9404 + 4.70935e-5 * d, a: 1, e: 0.016709 - 1.151e-9 * d, M: 356.0470 + 0.9856002585 * d };
      case 'moon': return { N: 125.1228 - 0.0529538083 * d, i: 5.1454, w: 318.0634 + 0.1643573223 * d, a: 60.2666, e: 0.0549, M: 115.3654 + 13.0649929509 * d };
      case 'mercury': return { N: 48.3313 + 3.24587e-5 * d, i: 7.0047 + 5e-8 * d, w: 29.1241 + 1.01444e-5 * d, a: 0.387098, e: 0.205635 + 5.59e-10 * d, M: 168.6562 + 4.0923344368 * d };
      case 'venus': return { N: 76.6799 + 2.4659e-5 * d, i: 3.3946 + 2.75e-8 * d, w: 54.891 + 1.38374e-5 * d, a: 0.72333, e: 0.006773 - 1.302e-9 * d, M: 48.0052 + 1.6021302244 * d };
      case 'mars': return { N: 49.5574 + 2.11081e-5 * d, i: 1.8497 - 1.78e-8 * d, w: 286.5016 + 2.92961e-5 * d, a: 1.523688, e: 0.093405 + 2.516e-9 * d, M: 18.6021 + 0.5240207766 * d };
      case 'jupiter': return { N: 100.4542 + 2.76854e-5 * d, i: 1.303 - 1.557e-7 * d, w: 273.8777 + 1.64505e-5 * d, a: 5.20256, e: 0.048498 + 4.469e-9 * d, M: 19.895 + 0.0830853001 * d };
      case 'saturn': return { N: 113.6634 + 2.3898e-5 * d, i: 2.4886 - 1.081e-7 * d, w: 339.3939 + 2.97661e-5 * d, a: 9.55475, e: 0.055546 - 9.499e-9 * d, M: 316.967 + 0.0334442282 * d };
      case 'uranus': return { N: 74.0005 + 1.3978e-5 * d, i: 0.7733 + 1.9e-8 * d, w: 96.6612 + 3.0565e-5 * d, a: 19.18171 - 1.55e-8 * d, e: 0.047318 + 7.45e-9 * d, M: 142.5905 + 0.011725806 * d };
      case 'neptune': return { N: 131.7806 + 3.0173e-5 * d, i: 1.77 - 2.55e-7 * d, w: 272.8461 - 6.027e-6 * d, a: 30.05826 + 3.313e-8 * d, e: 0.008606 + 2.15e-9 * d, M: 260.2471 + 0.005995147 * d };
    }
  }

  // heliocentric (or geocentric for moon) ecliptic lon/lat/r from elements
  function orbitPos(el) {
    const M = norm(el.M), E = kepler(M, el.e);
    const xv = el.a * (cos(E) - el.e), yv = el.a * Math.sqrt(1 - el.e * el.e) * sin(E);
    const v = atan2(yv, xv), r = Math.hypot(xv, yv);
    const N = el.N, w = el.w, i = el.i;
    const xh = r * (cos(N) * cos(v + w) - sin(N) * sin(v + w) * cos(i));
    const yh = r * (sin(N) * cos(v + w) + cos(N) * sin(v + w) * cos(i));
    const zh = r * sin(v + w) * sin(i);
    return { lon: norm(atan2(yh, xh)), lat: atan2(zh, Math.hypot(xh, yh)), r };
  }

  function sunPos(d) {
    const el = elements('sun', d);
    const M = norm(el.M), E = kepler(M, el.e);
    const xv = cos(E) - el.e, yv = Math.sqrt(1 - el.e * el.e) * sin(E);
    return { lon: norm(atan2(yv, xv) + el.w), r: Math.hypot(xv, yv), M, w: el.w };
  }

  function moonLon(d) {
    const el = elements('moon', d), p = orbitPos(el), s = sunPos(d);
    const Mm = norm(el.M), Ms = s.M;
    const Ls = norm(Ms + s.w), Lm = norm(Mm + el.w + el.N);
    const D = Lm - Ls, F = Lm - el.N;
    let lon = p.lon
      - 1.274 * sin(Mm - 2 * D) + 0.658 * sin(2 * D) - 0.186 * sin(Ms)
      - 0.059 * sin(2 * Mm - 2 * D) - 0.057 * sin(Mm - 2 * D + Ms) + 0.053 * sin(Mm + 2 * D)
      + 0.046 * sin(2 * D - Ms) + 0.041 * sin(Mm - Ms) - 0.035 * sin(D)
      - 0.031 * sin(Mm + Ms) - 0.015 * sin(2 * F - 2 * D) + 0.011 * sin(Mm - 4 * D);
    return norm(lon);
  }

  function plutoHelio(d) {
    const S = 50.03 + 0.033459652 * d, P = 238.95 + 0.003968789 * d;
    let lon = 238.9508 + 0.00400703 * d
      - 19.799 * sin(P) + 19.848 * cos(P) + 0.897 * sin(2 * P) - 4.956 * cos(2 * P)
      + 0.610 * sin(3 * P) + 1.211 * cos(3 * P) - 0.341 * sin(4 * P) - 0.190 * cos(4 * P)
      + 0.128 * sin(5 * P) - 0.034 * cos(5 * P) - 0.038 * sin(6 * P) + 0.031 * cos(6 * P)
      + 0.020 * sin(S - P) - 0.010 * cos(S - P);
    const lat = -3.9082 - 5.453 * sin(P) - 14.975 * cos(P) + 3.527 * sin(2 * P) + 1.673 * cos(2 * P)
      - 1.051 * sin(3 * P) + 0.328 * cos(3 * P) + 0.179 * sin(4 * P) - 0.292 * cos(4 * P)
      + 0.019 * sin(5 * P) + 0.100 * cos(5 * P) - 0.031 * sin(6 * P) - 0.026 * cos(6 * P) + 0.011 * cos(S - P);
    const r = 40.72 + 6.68 * sin(P) + 6.90 * cos(P) - 1.18 * sin(2 * P) - 0.03 * cos(2 * P)
      + 0.15 * sin(3 * P) - 0.14 * cos(3 * P);
    return { lon: norm(lon), lat, r };
  }

  // nutation in longitude (degrees), short series
  function nutLon(d) {
    const Om = 125.04452 - 0.0529538083 * d, L = 280.4665 + 0.98564736 * d, Lp = 218.3165 + 13.17639648 * d;
    return (-17.20 * sin(Om) - 1.32 * sin(2 * L) - 0.23 * sin(2 * Lp) + 0.21 * sin(2 * Om)) / 3600;
  }
  // apparent geocentric longitude: light-time, annual aberration, nutation
  function geoLon(name, d) {
    const dpsi = nutLon(d);
    if (name === 'sun') return norm(sunPos(d).lon - 20.496 / 3600 + dpsi);
    if (name === 'moon') return norm(moonLon(d) + dpsi);
    let g = geoRaw(name, d, d);
    for (let k = 0; k < 2; k++) g = geoRaw(name, d - 0.0057755183 * g.dist, d);
    const ls = sunPos(d).lon;
    const ab = -20.496 / 3600 * cos(ls - g.lon) / cos(g.lat);
    return norm(g.lon + ab + dpsi);
  }

  function geoRaw(name, d, dEarth) {
    let h;
    if (name === 'pluto') h = plutoHelio(d);
    else {
      h = orbitPos(elements(name, d));
      const Mj = norm(elements('jupiter', d).M), Ms = norm(elements('saturn', d).M), Mu = norm(elements('uranus', d).M);
      if (name === 'jupiter') h.lon += -0.332 * sin(2 * Mj - 5 * Ms - 67.6) - 0.056 * sin(2 * Mj - 2 * Ms + 21)
        + 0.042 * sin(3 * Mj - 5 * Ms + 21) - 0.036 * sin(Mj - 2 * Ms) + 0.022 * cos(Mj - Ms)
        + 0.023 * sin(2 * Mj - 3 * Ms + 52) - 0.016 * sin(Mj - 5 * Ms - 69);
      if (name === 'saturn') {
        h.lon += 0.812 * sin(2 * Mj - 5 * Ms - 67.6) - 0.229 * cos(2 * Mj - 4 * Ms - 2)
          + 0.119 * sin(Mj - 2 * Ms - 3) + 0.046 * sin(2 * Mj - 6 * Ms - 69) + 0.014 * sin(Mj - 3 * Ms + 32);
        h.lat += -0.020 * cos(2 * Mj - 4 * Ms - 2) + 0.018 * sin(2 * Mj - 6 * Ms - 49);
      }
      if (name === 'uranus') h.lon += 0.040 * sin(Ms - 2 * Mu + 6) + 0.035 * sin(Ms - 3 * Mu + 33) - 0.015 * sin(Mj - Mu + 20);
    }
    const s = sunPos(dEarth);
    const xh = h.r * cos(h.lon) * cos(h.lat), yh = h.r * sin(h.lon) * cos(h.lat), zh = h.r * sin(h.lat);
    const xg = xh + s.r * cos(s.lon), yg = yh + s.r * sin(s.lon);
    return { lon: norm(atan2(yg, xg)), lat: atan2(zh, Math.hypot(xg, yg)), dist: Math.hypot(xg, yg, zh) };
  }

  const PLANETS = ['sun', 'moon', 'mercury', 'venus', 'mars', 'jupiter', 'saturn', 'uranus', 'neptune', 'pluto'];

  function planets(d) {
    return PLANETS.map(name => {
      const lon = geoLon(name, d);
      const before = geoLon(name, d - 0.5), after = geoLon(name, d + 0.5);
      let speed = after - before; if (speed > 180) speed -= 360; if (speed < -180) speed += 360;
      return { key: name, lon, speed, retro: speed < 0 };
    });
  }

  // Houses (Placidus). Returns cusps[0..11] (cusps[0] = ASC), asc, mc.
  function houses(ramc, eps, latDeg) {
    const mc = norm(atan2(sin(ramc), cos(ramc) * cos(eps)));
    const asc = norm(atan2(cos(ramc), -(sin(ramc) * cos(eps) + tan(latDeg) * sin(eps))));
    const raToLon = ra => norm(atan2(sin(ra), cos(ra) * cos(eps)));
    const decOf = lon => Math.asin(sin(eps) * sin(lon)) * DEG;
    function cusp(f, above) {
      let ra = above ? ramc + 90 * f : ramc + 180 - 90 * f; // initial guess
      for (let i = 0; i < 50; i++) {
        const lon = raToLon(ra), dec = decOf(lon);
        let x = -tan(latDeg) * tan(dec); x = Math.max(-1, Math.min(1, x));
        const sda = Math.acos(x) * DEG;
        const next = above ? ramc + f * sda : ramc + 180 - f * (180 - sda);
        if (Math.abs(norm(next - ra + 180) - 180) < 1e-6) { ra = next; break; }
        ra = next;
      }
      return raToLon(ra);
    }
    const c = new Array(12);
    c[0] = asc; c[9] = mc; c[3] = norm(mc + 180); c[6] = norm(asc + 180);
    c[10] = cusp(1 / 3, true); c[11] = cusp(2 / 3, true);
    c[1] = cusp(2 / 3, false); c[2] = cusp(1 / 3, false);
    c[4] = norm(c[10] + 180); c[5] = norm(c[11] + 180); c[7] = norm(c[1] + 180); c[8] = norm(c[2] + 180);
    return { cusps: c, asc, mc, ramc };
  }

  // local date/time with tz offset (hours) -> chart
  function chart({ y, m, day, hour, minute, tz = 9, lat, lon, timeKnown = true }) {
    const ut = hour + minute / 60 - tz;
    const jd = julianDay(y, m, day, ut);
    const jdTT = jd + deltaT(y + (m - 0.5) / 12) / 86400;
    const d = jdTT - 2451543.5;
    const X = root.Astronomy;
    let pl, ramc, eps;
    if (X) {
      // High-precision path (astronomy-engine, VSOP87/ELP). UT is used as-is (ΔT = 0),
      // matching the convention of common Japanese horoscope sites.
      X.SetDeltaTFunction(() => 0);
      const ms = Date.UTC(y, m - 1, day) + ut * 3600000;
      const at = off => X.MakeTime(new Date(ms + off * 86400000));
      const lonOf = (name, t) => name === 'sun' ? X.SunPosition(t).elon
        : name === 'moon' ? X.EclipticGeoMoon(t).lon
        : X.Ecliptic(X.GeoVector(name[0].toUpperCase() + name.slice(1), t, true)).elon;
      pl = PLANETS.map(name => {
        const lonv = norm(lonOf(name, at(0)));
        let speed = lonOf(name, at(0.5)) - lonOf(name, at(-0.5));
        if (speed > 180) speed -= 360; if (speed < -180) speed += 360;
        return { key: name, lon: lonv, speed, retro: speed < 0 };
      });
      const t0 = at(0);
      ramc = norm(X.SiderealTime(t0) * 15 + lon);
      eps = X.e_tilt(t0).tobl;
    } else {
      pl = planets(d);
      const T = (jd - 2451545.0) / 36525;
      ramc = norm(280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T + lon);
      eps = 23.4393 - 3.563e-7 * d;
    }
    const h = timeKnown ? houses(ramc, eps, lat) : null;
    return { jd, d, planets: pl, houses: h };
  }

  function houseOf(lon, cusps) {
    for (let i = 0; i < 12; i++) {
      const a = cusps[i], b = cusps[(i + 1) % 12];
      const span = norm(b - a), off = norm(lon - a);
      if (off < span) return i + 1;
    }
    return 1;
  }

  const api = { chart, houseOf, norm, julianDay, geoLon, PLANETS };
  if (typeof module !== 'undefined') module.exports = api; else root.Astro = api;
})(typeof window !== 'undefined' ? window : globalThis);
