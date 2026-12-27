
/* Client-side geocentric apparent ephemeris for the Thoth chart.
   Planets: JPL/Standish Keplerian elements (1800-2050), light-time, precession, nutation.
   Sun: Meeus ch. 25. Moon: Meeus ch. 47 truncated ELP-2000/82.
   Constellations: IAU/Delporte boundaries via Roman 1987, B1875. */
(function (root) {
  "use strict";

  var DEG = Math.PI / 180;
  var RAD = 180 / Math.PI;
  var J2000 = 2451545.0;
  var AU_KM = 149597870.7;
  var C_AUD = 173.1446326846693;
  var EMB = 0.01215058560962404; // Moon / (Earth+Moon)

  function sind(x) { return Math.sin(x * DEG); }
  function cosd(x) { return Math.cos(x * DEG); }
  function tand(x) { return Math.tan(x * DEG); }
  function norm360(x) { x %= 360; return x < 0 ? x + 360 : x; }
  function norm180(x) { x = norm360(x); return x > 180 ? x - 360 : x; }
  function wrapDiff(a, b) { return norm180(a - b); }

  function julianDate(date) {
    return date.getTime() / 86400000 + 2440587.5;
  }

  function deltaTSeconds(jd) {
    var y = 2000 + (jd - J2000) / 365.25;
    var t = y - 2000;
    return 62.92 + 0.32217 * t + 0.005589 * t * t;
  }

  function centuriesTT(jdUTC) {
    var jdTT = jdUTC + deltaTSeconds(jdUTC) / 86400;
    return { jdTT: jdTT, T: (jdTT - J2000) / 36525 };
  }

  // JPL Table 1, 1800-2050, mean ecliptic J2000. e in radians as published.
  var ELEMENTS = {
    Mercury: [0.38709927, 0.00000037, 0.20563593, 0.00001906, 7.00497902, -0.00594749, 252.25032350, 149472.67411175, 77.45779628, 0.16047689, 48.33076593, -0.12534081],
    Venus:   [0.72333566, 0.00000390, 0.00677672, -0.00004107, 3.39467605, -0.00078890, 181.97909950, 58517.81538729, 131.60246718, 0.00268329, 76.67984255, -0.27769418],
    EMB:     [1.00000261, 0.00000562, 0.01671123, -0.00004392, -0.00001531, -0.01294668, 100.46457166, 35999.37244981, 102.93768193, 0.32327364, 0.0, 0.0],
    Mars:    [1.52371034, 0.00001847, 0.09339410, 0.00007882, 1.84969142, -0.00813131, -4.55343205, 19140.30268499, -23.94362959, 0.44441088, 49.55953891, -0.29257343],
    Jupiter: [5.20288700, -0.00011607, 0.04838624, -0.00013253, 1.30439695, -0.00183714, 34.39644051, 3034.74612775, 14.72847983, 0.21252668, 100.47390909, 0.20469106],
    Saturn:  [9.53667594, -0.00125060, 0.05386179, -0.00050991, 2.48599187, 0.00193609, 49.95424423, 1222.49362201, 92.59887831, -0.41897216, 113.66242448, -0.28867794],
    Uranus:  [19.18916464, -0.00196176, 0.04725744, -0.00004397, 0.77263783, -0.00242939, 313.23810451, 428.48202785, 170.95427630, 0.40805281, 74.01692503, 0.04240589],
    Neptune: [30.06992276, 0.00026291, 0.00859048, 0.00005105, 1.77004347, 0.00035372, -55.12002969, 218.45945325, 44.96476227, -0.32241464, 131.78422574, -0.00508664],
    Pluto:   [39.48211675, -0.00031596, 0.24882730, 0.00005170, 17.14001206, 0.00004818, 238.92903833, 145.20780515, 224.06891629, -0.04062942, 110.30393684, -0.01183482]
  };

  function keplerE(Mdeg, e) {
    var eStar = e * RAD;
    var M = norm180(Mdeg);
    var E = M + eStar * sind(M);
    for (var n = 0; n < 12; n++) {
      var dM = M - (E - eStar * sind(E));
      var dE = dM / (1 - e * cosd(E));
      E += dE;
      if (Math.abs(dE) < 1e-10) break;
    }
    return E;
  }

  function heliocentric(name, T) {
    var el = ELEMENTS[name];
    var a = el[0] + el[1] * T;
    var e = el[2] + el[3] * T;
    var I = el[4] + el[5] * T;
    var L = el[6] + el[7] * T;
    var peri = el[8] + el[9] * T;
    var node = el[10] + el[11] * T;
    var w = peri - node;
    var M = L - peri;
    var E = keplerE(M, e);
    var xp = a * (cosd(E) - e);
    var yp = a * Math.sqrt(1 - e * e) * sind(E);
    var cw = cosd(w), sw = sind(w), cn = cosd(node), sn = sind(node), cI = cosd(I), sI = sind(I);
    return {
      x: (cw * cn - sw * sn * cI) * xp + (-sw * cn - cw * sn * cI) * yp,
      y: (cw * sn + sw * cn * cI) * xp + (-sw * sn + cw * cn * cI) * yp,
      z: (sw * sI) * xp + (cw * sI) * yp
    };
  }

  function moonEcliptic(T) {
    // Meeus, Astronomical Algorithms, ch. 47. Longitude/latitude in degrees, distance km.
    var Lp = norm360(218.3164477 + 481267.88123421 * T - 0.0015786 * T * T + T * T * T / 538841 - T * T * T * T / 65194000);
    var D = norm360(297.8501921 + 445267.1114034 * T - 0.0018819 * T * T + T * T * T / 545868 - T * T * T * T / 113065000);
    var M = norm360(357.5291092 + 35999.0502909 * T - 0.0001536 * T * T + T * T * T / 24490000);
    var Mp = norm360(134.9633964 + 477198.8675055 * T + 0.0087414 * T * T + T * T * T / 69699 - T * T * T * T / 14712000);
    var F = norm360(93.2720950 + 483202.0175233 * T - 0.0036539 * T * T - T * T * T / 3526000 + T * T * T * T / 863310000);
    var A1 = norm360(119.75 + 131.849 * T);
    var A2 = norm360(53.09 + 479264.290 * T);
    var A3 = norm360(313.45 + 481266.484 * T);
    var E = 1 - 0.002516 * T - 0.0000074 * T * T;
    var E2 = E * E;

    var lr = [
      [0,0,1,0,6288774,-20905355],[2,0,-1,0,1274027,-3699111],[2,0,0,0,658314,-2955968],
      [0,0,2,0,213618,-569925],[0,1,0,0,-185116,48888],[0,0,0,2,-114332,-3149],
      [2,0,-2,0,58793,246158],[2,-1,-1,0,57066,-152138],[2,0,1,0,53322,-170733],
      [2,-1,0,0,45758,-204586],[0,1,-1,0,-40923,-129620],[1,0,0,0,-34720,108743],
      [0,1,1,0,-30383,104755],[2,0,0,-2,15327,10321],[0,0,1,2,-12528,0],
      [0,0,1,-2,10980,79661],[4,0,-1,0,10675,-34782],[0,0,3,0,10034,-23210],
      [4,0,-2,0,8548,-21636],[2,1,-1,0,-7888,24208],[2,1,0,0,-6766,30824],
      [1,0,-1,0,-5163,-8379],[1,1,0,0,4987,-16675],[2,-1,1,0,4036,-12831],
      [2,0,2,0,3994,-10445],[4,0,0,0,3861,-11650],[2,0,-3,0,3665,14403],
      [0,1,-2,0,-2689,-7003],[2,0,-1,2,-2602,0],[2,-1,-2,0,2390,10056],
      [1,0,1,0,-2348,6322],[2,-2,0,0,2236,-9884],[0,1,2,0,-2120,5751],
      [0,2,0,0,-2069,0],[2,-2,-1,0,2048,-4950],[2,0,1,-2,-1773,4130],
      [2,0,0,2,-1595,0],[4,-1,-1,0,1215,-3958],[0,0,2,2,-1110,0],
      [3,0,-1,0,-892,3258],[2,1,1,0,-810,2616],[4,-1,-2,0,759,-1897],
      [0,2,-1,0,-713,-2117],[2,2,-1,0,-700,2354],[2,1,-2,0,691,0],
      [2,-1,0,-2,596,0],[4,0,1,0,549,-1423],[0,0,4,0,537,-1117],
      [4,-1,0,0,520,-1571],[1,0,-2,0,-487,-1739],[2,1,0,-2,-399,0],
      [0,0,2,-2,-381,-4421],[1,1,1,0,351,0],[3,0,-2,0,-340,0],
      [4,0,-3,0,330,0],[2,-1,2,0,327,0],[0,2,1,0,-323,1165],
      [1,1,-1,0,299,0],[2,0,3,0,294,0],[2,0,-1,-2,0,8752]
    ];
    var bt = [
      [0,0,0,1,5128122],[0,0,1,1,280602],[0,0,1,-1,277693],[2,0,0,-1,173237],
      [2,0,-1,1,55413],[2,0,-1,-1,46271],[2,0,0,1,32573],[0,0,2,1,17198],
      [2,0,1,-1,9266],[0,0,2,-1,8822],[2,-1,0,-1,8216],[2,0,-2,-1,4324],
      [2,0,1,1,4200],[2,1,0,-1,-3359],[2,-1,-1,1,2463],[2,-1,0,1,2211],
      [2,-1,-1,-1,2065],[0,1,-1,-1,-1870],[4,0,-1,-1,1828],[0,1,0,1,-1794],
      [0,0,0,3,-1749],[0,1,-1,1,-1565],[1,0,0,1,-1491],[0,1,1,1,-1475],
      [0,1,1,-1,-1410],[0,1,0,-1,-1344],[1,0,0,-1,-1335],[0,0,3,1,1107],
      [4,0,0,-1,1021],[4,0,-1,1,833],[0,0,1,-3,777],[4,0,-2,1,671],
      [2,0,0,-3,607],[2,0,2,-1,596],[2,-1,1,-1,491],[2,0,-2,1,-451],
      [0,0,3,-1,439],[2,0,2,1,422],[2,0,-3,-1,421],[2,1,-1,1,-366],
      [2,1,0,1,-351],[4,0,0,1,331],[2,-1,1,1,315],[2,-2,0,-1,302],
      [0,0,1,3,-283],[2,1,1,-1,-229],[1,1,0,-1,223],[1,1,0,1,223],
      [0,1,-2,-1,-220],[2,1,-1,-1,-220],[1,0,1,1,-185],[2,-1,-2,-1,181],
      [0,1,2,1,-177],[4,0,-2,-1,176],[4,-1,-1,-1,166],[1,0,1,-1,-164],
      [4,0,1,-1,132],[1,0,-1,-1,-119],[4,-1,0,-1,115],[2,-2,0,1,107]
    ];

    var sl = 0, sr = 0, sb = 0;
    for (var i = 0; i < lr.length; i++) {
      var t = lr[i];
      var arg = t[0] * D + t[1] * M + t[2] * Mp + t[3] * F;
      var eFac = t[1] === 0 ? 1 : (Math.abs(t[1]) === 1 ? E : E2);
      sl += t[4] * eFac * sind(arg);
      sr += t[5] * eFac * cosd(arg);
    }
    for (var j = 0; j < bt.length; j++) {
      var u = bt[j];
      var argb = u[0] * D + u[1] * M + u[2] * Mp + u[3] * F;
      var eFacb = u[1] === 0 ? 1 : (Math.abs(u[1]) === 1 ? E : E2);
      sb += u[4] * eFacb * sind(argb);
    }
    sl += 3958 * sind(A1) + 1962 * sind(Lp - F) + 318 * sind(A2);
    sb += -2235 * sind(Lp) + 382 * sind(A3) + 175 * sind(A1 - F) + 175 * sind(A1 + F) + 127 * sind(Lp - Mp) - 115 * sind(Lp + Mp);

    var lon = norm360(Lp + sl / 1e6);
    var lat = sb / 1e6;
    var dist = 385000.56 + sr / 1000;
    return { lon: lon, lat: lat, distKm: dist };
  }

  function nutation(T) {
    var omega = 125.04452 - 1934.136261 * T;
    var Ls = 280.4665 + 36000.7698 * T;
    var Lm = 218.3165 + 481267.8813 * T;
    var dpsi = (-17.20 * sind(omega) - 1.32 * sind(2 * Ls) - 0.23 * sind(2 * Lm) + 0.21 * sind(2 * omega)) / 3600;
    var deps = (9.20 * cosd(omega) + 0.57 * cosd(2 * Ls) + 0.10 * cosd(2 * Lm) - 0.09 * cosd(2 * omega)) / 3600;
    return { dpsi: dpsi, deps: deps };
  }

  function meanObliquity(T) {
    return 23.439291111 - 0.0130041667 * T - 1.63889e-7 * T * T + 5.03611e-7 * T * T * T;
  }

  function precessJ2000toDate(lon, lat, T) {
    // IAU 1976 / Lieske, ecliptic of J2000 to mean ecliptic of date. Meeus 21.
    var eta = (47.0029 * T - 0.03302 * T * T + 0.000060 * T * T * T) / 3600;
    var piA = (174.876384 * T + 0.000606 * T * T) / 3600; // not used directly
    var pA = (5029.0966 * T + 1.11113 * T * T - 0.000006 * T * T * T) / 3600;
    var PiA = 174.876384 + 3289.4789 * T / 3600 + 0.60622 * T * T / 3600;
    PiA = 174.876384 * 3600 + 3289.4789 * T + 0.60622 * T * T;
    PiA /= 3600;
    var lon0 = lon - PiA;
    var x = cosd(lat) * sind(lon0);
    var y = cosd(eta) * cosd(lat) * cosd(lon0) - sind(eta) * sind(lat);
    var z = sind(eta) * cosd(lat) * cosd(lon0) + cosd(eta) * sind(lat);
    var lon1 = norm360(Math.atan2(x, y) * RAD + pA + PiA);
    var lat1 = Math.asin(Math.max(-1, Math.min(1, z))) * RAD;
    return { lon: lon1, lat: lat1 };
  }

  function eclToEq(lon, lat, eps) {
    var sl = sind(lon), cl = cosd(lon), sb = sind(lat), cb = cosd(lat);
    var se = sind(eps), ce = cosd(eps);
    var ra = Math.atan2(sl * ce - tand(lat) * se, cl);
    var dec = Math.asin(Math.max(-1, Math.min(1, sb * ce + cb * se * sl)));
    ra = ra * RAD; if (ra < 0) ra += 360;
    return { ra: ra, dec: dec * RAD };
  }

  function precessEq(raDeg, decDeg, epoch1, epoch2) {
    var CDR = 0.17453292519943e-01;
    var CSR = CDR / 3600;
    var T = 0.001 * (epoch2 - epoch1);
    var ST = 0.001 * (epoch1 - 1900);
    var A = CSR * T * (23042.53 + ST * (139.75 + 0.06 * ST) + T * (30.23 - 0.27 * ST + 18.0 * T));
    var B = CSR * T * T * (79.27 + 0.66 * ST + 0.32 * T) + A;
    var C = CSR * T * (20046.85 - ST * (85.33 + 0.37 * ST) + T * (-42.67 - 0.37 * ST - 41.8 * T));
    var ra = raDeg * DEG, dec = decDeg * DEG;
    var x1 = [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)];
    var SINA = Math.sin(A), SINB = Math.sin(B), SINC = Math.sin(C);
    var COSA = Math.cos(A), COSB = Math.cos(B), COSC = Math.cos(C);
    var r = [
      [COSA * COSB * COSC - SINA * SINB, -COSA * SINB - SINA * COSB * COSC, -COSB * SINC],
      [SINA * COSB + COSA * SINB * COSC, COSA * COSB - SINA * SINB * COSC, -SINB * SINC],
      [COSA * SINC, -SINA * SINC, COSC]
    ];
    var x2 = [0, 0, 0];
    for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) x2[i] += r[i][j] * x1[j];
    var ra2 = Math.atan2(x2[1], x2[0]);
    if (ra2 < 0) ra2 += 2 * Math.PI;
    var dec2 = Math.asin(Math.max(-1, Math.min(1, x2[2])));
    return { raHours: (ra2 * 12 / Math.PI) % 24, dec: dec2 * RAD };
  }

  var IAU = null;
  function setIAU(rows) { IAU = rows; }

  function constellationB1875(raHours, dec) {
    if (!IAU) return "?";
    for (var i = 0; i < IAU.length; i++) {
      var ral = IAU[i][0], rau = IAU[i][1], decl = IAU[i][2], con = IAU[i][3];
      if (decl > dec) continue;
      if (rau <= raHours) continue;
      if (ral > raHours) continue;
      if (raHours >= ral && raHours < rau && decl <= dec) return con;
      break;
    }
    return "?";
  }

  function constellationOfDate(lon, lat, T, jdTT) {
    var nut = nutation(T);
    var eps = meanObliquity(T) + nut.deps;
    var eq = eclToEq(lon, lat, eps);
    var epoch = 2000 + (jdTT - J2000) / 365.25;
    var b = precessEq(eq.ra, eq.dec, epoch, 1875);
    return constellationB1875(b.raHours, b.dec);
  }

  function vecSub(a, b) { return { x: a.x - b.x, y: a.y - b.y, z: a.z - b.z }; }
  function vecLen(v) { return Math.sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
  function sph(v) {
    var r = vecLen(v);
    return { lon: norm360(Math.atan2(v.y, v.x) * RAD), lat: Math.asin(v.z / r) * RAD, r: r };
  }

  function earthHelio(T) {
    var emb = heliocentric("EMB", T);
    var moon = moonEcliptic(T);
    // Moon Meeus is geocentric mean ecliptic of date. Convert roughly to J2000 by inverse precession of longitude.
    var pA = (5029.0966 * T + 1.11113 * T * T) / 3600;
    var lonJ = moon.lon - pA;
    var dAU = moon.distKm / AU_KM;
    var mx = dAU * cosd(moon.lat) * cosd(lonJ);
    var my = dAU * cosd(moon.lat) * sind(lonJ);
    var mz = dAU * sind(moon.lat);
    return { x: emb.x - EMB * mx, y: emb.y - EMB * my, z: emb.z - EMB * mz };
  }

  function sunApparent(T) {
    // Meeus ch. 25, apparent longitude of date.
    var L0 = norm360(280.46646 + 36000.76983 * T + 0.0003032 * T * T);
    var M = 357.52911 + 35999.05029 * T - 0.0001537 * T * T;
    var C = (1.914602 - 0.004817 * T - 0.000014 * T * T) * sind(M)
      + (0.019993 - 0.000101 * T) * sind(2 * M)
      + 0.000289 * sind(3 * M);
    var trueLon = L0 + C;
    var omega = 125.04 - 1934.136 * T;
    var nut = nutation(T);
    var lon = norm360(trueLon - 0.00569 + nut.dpsi);
    var lat = 0;
    return { lon: lon, lat: lat };
  }

  function moonApparent(T) {
    var m = moonEcliptic(T);
    var nut = nutation(T);
    return { lon: norm360(m.lon + nut.dpsi), lat: m.lat, distKm: m.distKm };
  }

  function planetApparent(name, T, jdTT) {
    var earth = earthHelio(T);
    var tau = 0;
    var geo, dist;
    for (var i = 0; i < 3; i++) {
      var Tp = T - tau / 36525;
      var hel = heliocentric(name, Tp);
      geo = vecSub(hel, earth);
      dist = vecLen(geo);
      tau = dist / C_AUD;
    }
    var j2000 = sph(geo);
    var mean = precessJ2000toDate(j2000.lon, j2000.lat, T);
    var nut = nutation(T);
    // annual aberration in longitude, Meeus 23, sufficient near the ecliptic
    var sun = sunApparent(T);
    var dlon = (-20.4898 / 3600) * cosd(sun.lon - mean.lon) / Math.max(0.2, cosd(mean.lat));
    return { lon: norm360(mean.lon + nut.dpsi + dlon), lat: mean.lat, distAU: dist };
  }

  function bodyApparent(name, date) {
    var jd = julianDate(date);
    var tt = centuriesTT(jd);
    if (name === "Sun") return sunApparent(tt.T);
    if (name === "Moon") return moonApparent(tt.T);
    return planetApparent(name, tt.T, tt.jdTT);
  }

  var BODIES = [
    { name: "Sun", glyph: "☉", alwaysDirect: true },
    { name: "Moon", glyph: "☽", alwaysDirect: true },
    { name: "Mercury", glyph: "☿" },
    { name: "Venus", glyph: "♀" },
    { name: "Mars", glyph: "♂" },
    { name: "Jupiter", glyph: "♃" },
    { name: "Saturn", glyph: "♄" },
    { name: "Uranus", glyph: "♅" },
    { name: "Neptune", glyph: "♆" },
    { name: "Pluto", glyph: "♇" }
  ];

  function skyAt(date) {
    var jd = julianDate(date);
    var tt = centuriesTT(jd);
    var dtHours = 6;
    var earlier = new Date(date.getTime() - dtHours * 3600000);
    var later = new Date(date.getTime() + dtHours * 3600000);
    return BODIES.map(function (b) {
      var now = bodyApparent(b.name, date);
      var lon0 = bodyApparent(b.name, earlier).lon;
      var lon1 = bodyApparent(b.name, later).lon;
      var speed = wrapDiff(lon1, lon0) / (2 * dtHours / 24);
      var retro = b.alwaysDirect ? false : speed < 0;
      var con = constellationOfDate(now.lon, now.lat, tt.T, tt.jdTT);
      var eclCon = constellationOfDate(now.lon, 0, tt.T, tt.jdTT);
      return {
        name: b.name,
        glyph: b.glyph,
        lon: now.lon,
        lat: now.lat,
        speed: speed,
        retrograde: retro,
        constellation: con,
        eclipticConstellation: eclCon
      };
    });
  }

  function iauEclipticArcs(date) {
    var jd = julianDate(date);
    var tt = centuriesTT(jd);
    var arcs = [];
    var prev = null, start = 0;
    for (var i = 0; i <= 3600; i++) {
      var lon = (i / 10) % 360;
      var con = constellationOfDate(i === 3600 ? 0 : lon, 0, tt.T, tt.jdTT);
      if (prev === null) { prev = con; start = 0; }
      else if (con !== prev || i === 3600) {
        arcs.push({ con: prev, start: start, end: i === 3600 ? 360 : i / 10 });
        prev = con;
        start = i / 10;
      }
    }
    return arcs;
  }

  var api = {
    BODIES: BODIES,
    julianDate: julianDate,
    skyAt: skyAt,
    bodyApparent: bodyApparent,
    iauEclipticArcs: iauEclipticArcs,
    constellationOfDate: function (lon, lat, date) {
      var tt = centuriesTT(julianDate(date));
      return constellationOfDate(lon, lat, tt.T, tt.jdTT);
    },
    setIAU: setIAU,
    norm360: norm360
  };
  root.ThothEphemeris = api;
})(typeof globalThis !== "undefined" ? globalThis : this);
var IAU_BOUNDS = [[0.0, 24.0, 88.0, "UMi"], [8.0, 14.5, 86.5, "UMi"], [21.0, 23.0, 86.1667, "UMi"], [18.0, 21.0, 86.0, "UMi"], [0.0, 8.0, 85.0, "Cep"], [9.1667, 10.6667, 82.0, "Cam"], [0.0, 5.0, 80.0, "Cep"], [10.6667, 14.5, 80.0, "Cam"], [17.5, 18.0, 80.0, "UMi"], [20.1667, 21.0, 80.0, "Dra"], [0.0, 3.5083, 77.0, "Cep"], [11.5, 13.5833, 77.0, "Cam"], [16.5333, 17.5, 75.0, "UMi"], [20.1667, 20.6667, 75.0, "Cep"], [7.9667, 9.1667, 73.5, "Cam"], [9.1667, 11.3333, 73.5, "Dra"], [13.0, 16.5333, 70.0, "UMi"], [3.1, 3.4167, 68.0, "Cas"], [20.4167, 20.6667, 67.0, "Dra"], [11.3333, 12.0, 66.5, "Dra"], [0.0, 0.3333, 66.0, "Cep"], [14.0, 15.6667, 66.0, "UMi"], [23.5833, 24.0, 66.0, "Cep"], [12.0, 13.5, 64.0, "Dra"], [13.5, 14.4167, 63.0, "Dra"], [23.1667, 23.5833, 63.0, "Cep"], [6.1, 7.0, 62.0, "Cam"], [20.0, 20.4167, 61.5, "Dra"], [20.5367, 20.6, 60.9167, "Cep"], [7.0, 7.9667, 60.0, "Cam"], [7.9667, 8.4167, 60.0, "UMa"], [19.7667, 20.0, 59.5, "Dra"], [20.0, 20.5367, 59.5, "Cep"], [22.8667, 23.1667, 59.0833, "Cep"], [0.0, 2.4333, 58.5, "Cas"], [19.4167, 19.7667, 58.0, "Dra"], [1.7, 1.9083, 57.5, "Cas"], [2.4333, 3.1, 57.0, "Cas"], [3.1, 3.1667, 57.0, "Cam"], [22.3167, 22.8667, 56.25, "Cep"], [5.0, 6.1, 56.0, "Cam"], [14.0333, 14.4167, 55.5, "UMa"], [14.4167, 19.4167, 55.5, "Dra"], [3.1667, 3.3333, 55.0, "Cam"], [22.1333, 22.3167, 55.0, "Cep"], [20.6, 21.9667, 54.8333, "Cep"], [0.0, 1.7, 54.0, "Cas"], [6.1, 6.5, 54.0, "Lyn"], [12.0833, 13.5, 53.0, "UMa"], [15.25, 15.75, 53.0, "Dra"], [21.9667, 22.1333, 52.75, "Cep"], [3.3333, 5.0, 52.5, "Cam"], [22.8667, 23.3333, 52.5, "Cas"], [15.75, 17.0, 51.5, "Dra"], [2.0417, 2.5167, 50.5, "Per"], [17.0, 18.2333, 50.5, "Dra"], [0.0, 1.3667, 50.0, "Cas"], [1.3667, 1.6667, 50.0, "Per"], [6.5, 6.8, 50.0, "Lyn"], [23.3333, 24.0, 50.0, "Cas"], [13.5, 14.0333, 48.5, "UMa"], [0.0, 1.1167, 48.0, "Cas"], [23.5833, 24.0, 48.0, "Cas"], [18.175, 18.2333, 47.5, "Her"], [18.2333, 19.0833, 47.5, "Dra"], [19.0833, 19.1667, 47.5, "Cyg"], [1.6667, 2.0417, 47.0, "Per"], [8.4167, 9.1667, 47.0, "UMa"], [0.1667, 0.8667, 46.0, "Cas"], [12.0, 12.0833, 45.0, "UMa"], [6.8, 7.3667, 44.5, "Lyn"], [21.9083, 21.9667, 44.0, "Cyg"], [21.875, 21.9083, 43.75, "Cyg"], [19.1667, 19.4, 43.5, "Cyg"], [9.1667, 10.1667, 42.0, "UMa"], [10.1667, 10.7833, 40.0, "UMa"], [15.4333, 15.75, 40.0, "Boo"], [15.75, 16.3333, 40.0, "Her"], [9.25, 9.5833, 39.75, "Lyn"], [0.0, 2.5167, 36.75, "And"], [2.5167, 2.5667, 36.75, "Per"], [19.3583, 19.4, 36.5, "Lyr"], [4.5, 4.6917, 36.0, "Per"], [21.7333, 21.875, 36.0, "Cyg"], [21.875, 22.0, 36.0, "Lac"], [6.5333, 7.3667, 35.5, "Aur"], [7.3667, 7.75, 35.5, "Lyn"], [0.0, 2.0, 35.0, "And"], [22.0, 22.8167, 35.0, "Lac"], [22.8167, 22.8667, 34.5, "Lac"], [22.8667, 23.5, 34.5, "And"], [2.5667, 2.7167, 34.0, "Per"], [10.7833, 11.0, 34.0, "UMa"], [12.0, 12.3333, 34.0, "CVn"], [7.75, 9.25, 33.5, "Lyn"], [9.25, 9.8833, 33.5, "LMi"], [0.7167, 1.4083, 33.0, "And"], [15.1833, 15.4333, 33.0, "Boo"], [23.5, 23.75, 32.0833, "And"], [12.3333, 13.25, 32.0, "CVn"], [23.75, 24.0, 31.3333, "And"], [13.9583, 14.0333, 30.75, "CVn"], [2.4167, 2.7167, 30.6667, "Tri"], [2.7167, 4.5, 30.6667, "Per"], [4.5, 4.75, 30.0, "Aur"], [18.175, 19.3583, 30.0, "Lyr"], [11.0, 12.0, 29.0, "UMa"], [19.6667, 20.9167, 29.0, "Cyg"], [4.75, 5.8833, 28.5, "Aur"], [9.8833, 10.5, 28.5, "LMi"], [13.25, 13.9583, 28.5, "CVn"], [0.0, 0.0667, 28.0, "And"], [1.4083, 1.6667, 28.0, "Tri"], [5.8833, 6.5333, 28.0, "Aur"], [7.8833, 8.0, 28.0, "Gem"], [20.9167, 21.7333, 28.0, "Cyg"], [19.2583, 19.6667, 27.5, "Cyg"], [1.9167, 2.4167, 27.25, "Tri"], [16.1667, 16.3333, 27.0, "CrB"], [15.0833, 15.1833, 26.0, "Boo"], [15.1833, 16.1667, 26.0, "CrB"], [18.3667, 18.8667, 26.0, "Lyr"], [10.75, 11.0, 25.5, "LMi"], [18.8667, 19.2583, 25.5, "Lyr"], [1.6667, 1.9167, 25.0, "Tri"], [0.7167, 0.85, 23.75, "Psc"], [10.5, 10.75, 23.5, "LMi"], [21.25, 21.4167, 23.5, "Vul"], [5.7, 5.8833, 22.8333, "Tau"], [0.0667, 0.1417, 22.0, "And"], [15.9167, 16.0333, 22.0, "Ser"], [5.8833, 6.2167, 21.5, "Gem"], [19.8333, 20.25, 21.25, "Vul"], [18.8667, 19.25, 21.0833, "Vul"], [0.1417, 0.85, 21.0, "And"], [20.25, 20.5667, 20.5, "Vul"], [7.8083, 7.8833, 20.0, "Gem"], [20.5667, 21.25, 19.5, "Vul"], [19.25, 19.8333, 19.1667, "Vul"], [3.2833, 3.3667, 19.0, "Ari"], [18.8667, 19.0, 18.5, "Sge"], [5.7, 5.7667, 18.0, "Ori"], [6.2167, 6.3083, 17.5, "Gem"], [19.0, 19.8333, 16.1667, "Sge"], [4.9667, 5.3333, 16.0, "Tau"], [15.9167, 16.0833, 16.0, "Her"], [19.8333, 20.25, 15.75, "Sge"], [4.6167, 4.9667, 15.5, "Tau"], [5.3333, 5.6, 15.5, "Tau"], [12.8333, 13.5, 15.0, "Com"], [17.25, 18.25, 14.3333, "Her"], [11.8667, 12.8333, 14.0, "Com"], [7.5, 7.8083, 13.5, "Gem"], [16.75, 17.25, 12.8333, "Her"], [0.0, 0.1417, 12.5, "Peg"], [5.6, 5.7667, 12.5, "Tau"], [7.0, 7.5, 12.5, "Gem"], [21.1167, 21.3333, 12.5, "Peg"], [6.3083, 6.9333, 12.0, "Gem"], [18.25, 18.8667, 12.0, "Her"], [20.875, 21.05, 11.8333, "Del"], [21.05, 21.1167, 11.8333, "Peg"], [11.5167, 11.8667, 11.0, "Leo"], [6.2417, 6.3083, 10.0, "Ori"], [6.9333, 7.0, 10.0, "Gem"], [7.8083, 7.925, 10.0, "Cnc"], [23.8333, 24.0, 10.0, "Peg"], [1.6667, 3.2833, 9.9167, "Ari"], [20.1417, 20.3, 8.5, "Del"], [13.5, 15.0833, 8.0, "Boo"], [22.75, 23.8333, 7.5, "Peg"], [7.925, 9.25, 7.0, "Cnc"], [9.25, 10.75, 7.0, "Leo"], [18.25, 18.6622, 6.25, "Oph"], [18.6622, 18.8667, 6.25, "Aql"], [20.8333, 20.875, 6.0, "Del"], [7.0, 7.0167, 5.5, "CMi"], [18.25, 18.425, 4.5, "Ser"], [16.0833, 16.75, 4.0, "Her"], [18.25, 18.425, 3.0, "Oph"], [21.4667, 21.6667, 2.75, "Peg"], [0.0, 2.0, 2.0, "Psc"], [18.5833, 18.8667, 2.0, "Ser"], [20.3, 20.8333, 2.0, "Del"], [20.8333, 21.3333, 2.0, "Equ"], [21.3333, 21.4667, 2.0, "Peg"], [22.0, 22.75, 2.0, "Peg"], [21.6667, 22.0, 1.75, "Peg"], [7.0167, 7.2, 1.5, "CMi"], [3.5833, 4.6167, 0.0, "Tau"], [4.6167, 4.6667, 0.0, "Ori"], [7.2, 8.0833, 0.0, "CMi"], [14.6667, 15.0833, 0.0, "Vir"], [17.8333, 18.25, 0.0, "Oph"], [2.65, 3.2833, -1.75, "Cet"], [3.2833, 3.5833, -1.75, "Tau"], [15.0833, 16.2667, -3.25, "Ser"], [4.6667, 5.0833, -4.0, "Ori"], [5.8333, 6.2417, -4.0, "Ori"], [17.8333, 17.9667, -4.0, "Ser"], [18.25, 18.5833, -4.0, "Ser"], [18.5833, 18.8667, -4.0, "Aql"], [22.75, 23.8333, -4.0, "Psc"], [10.75, 11.5167, -6.0, "Leo"], [11.5167, 11.8333, -6.0, "Vir"], [0.0, 0.3333, -7.0, "Psc"], [23.8333, 24.0, -7.0, "Psc"], [14.25, 14.6667, -8.0, "Vir"], [15.9167, 16.2667, -8.0, "Oph"], [20.0, 20.5333, -9.0, "Aql"], [21.3333, 21.8667, -9.0, "Aqr"], [17.1667, 17.9667, -10.0, "Oph"], [5.8333, 8.0833, -11.0, "Mon"], [4.9167, 5.0833, -11.0, "Eri"], [5.0833, 5.8333, -11.0, "Ori"], [8.0833, 8.3667, -11.0, "Hya"], [9.5833, 10.75, -11.0, "Sex"], [11.8333, 12.8333, -11.0, "Vir"], [17.5833, 17.6667, -11.6667, "Oph"], [18.8667, 20.0, -12.0333, "Aql"], [4.8333, 4.9167, -14.5, "Eri"], [20.5333, 21.3333, -15.0, "Aqr"], [17.1667, 18.25, -16.0, "Ser"], [18.25, 18.8667, -16.0, "Sct"], [8.3667, 8.5833, -17.0, "Hya"], [16.2667, 16.375, -18.25, "Oph"], [8.5833, 9.0833, -19.0, "Hya"], [10.75, 10.8333, -19.0, "Crt"], [16.2667, 16.375, -19.25, "Sco"], [15.6667, 15.9167, -20.0, "Lib"], [12.5833, 12.8333, -22.0, "Crv"], [12.8333, 14.25, -22.0, "Vir"], [9.0833, 9.75, -24.0, "Hya"], [1.6667, 2.65, -24.3833, "Cet"], [2.65, 3.75, -24.3833, "Eri"], [10.8333, 11.8333, -24.5, "Crt"], [11.8333, 12.5833, -24.5, "Crv"], [14.25, 14.9167, -24.5, "Lib"], [16.2667, 16.75, -24.5833, "Oph"], [0.0, 1.6667, -25.5, "Cet"], [21.3333, 21.8667, -25.5, "Cap"], [21.8667, 23.8333, -25.5, "Aqr"], [23.8333, 24.0, -25.5, "Cet"], [9.75, 10.25, -26.5, "Hya"], [4.7, 4.8333, -27.25, "Eri"], [4.8333, 6.1167, -27.25, "Lep"], [20.0, 21.3333, -28.0, "Cap"], [10.25, 10.5833, -29.1667, "Hya"], [12.5833, 14.9167, -29.5, "Hya"], [14.9167, 15.6667, -29.5, "Lib"], [15.6667, 16.0, -29.5, "Sco"], [4.5833, 4.7, -30.0, "Eri"], [16.75, 17.6, -30.0, "Oph"], [17.6, 17.8333, -30.0, "Sgr"], [10.5833, 10.8333, -31.1667, "Hya"], [6.1167, 7.3667, -33.0, "CMa"], [12.25, 12.5833, -33.0, "Hya"], [10.8333, 12.25, -35.0, "Hya"], [3.5, 3.75, -36.0, "For"], [8.3667, 9.3667, -36.75, "Pyx"], [4.2667, 4.5833, -37.0, "Eri"], [17.8333, 19.1667, -37.0, "Sgr"], [21.3333, 23.0, -37.0, "PsA"], [23.0, 23.3333, -37.0, "Scl"], [3.0, 3.5, -39.5833, "For"], [9.3667, 11.0, -39.75, "Ant"], [0.0, 1.6667, -40.0, "Scl"], [1.6667, 3.0, -40.0, "For"], [3.8667, 4.2667, -40.0, "Eri"], [23.3333, 24.0, -40.0, "Scl"], [14.1667, 14.9167, -42.0, "Cen"], [15.6667, 16.0, -42.0, "Lup"], [16.0, 16.4208, -42.0, "Sco"], [4.8333, 5.0, -43.0, "Cae"], [5.0, 6.5833, -43.0, "Col"], [8.0, 8.3667, -43.0, "Pup"], [3.4167, 3.8667, -44.0, "Eri"], [16.4208, 17.8333, -45.5, "Sco"], [17.8333, 19.1667, -45.5, "CrA"], [19.1667, 20.3333, -45.5, "Sgr"], [20.3333, 21.3333, -45.5, "Mic"], [3.0, 3.4167, -46.0, "Eri"], [4.5, 4.8333, -46.5, "Cae"], [15.3333, 15.6667, -48.0, "Lup"], [0.0, 2.3333, -48.1667, "Phe"], [2.6667, 3.0, -49.0, "Eri"], [4.0833, 4.2667, -49.0, "Hor"], [4.2667, 4.5, -49.0, "Cae"], [21.3333, 22.0, -50.0, "Gru"], [6.0, 8.0, -50.75, "Pup"], [8.0, 8.1667, -50.75, "Vel"], [2.4167, 2.6667, -51.0, "Eri"], [3.8333, 4.0833, -51.0, "Hor"], [0.0, 1.8333, -51.5, "Phe"], [6.0, 6.1667, -52.5, "Car"], [8.1667, 8.45, -53.0, "Vel"], [3.5, 3.8333, -53.1667, "Hor"], [3.8333, 4.0, -53.1667, "Dor"], [0.0, 1.5833, -53.5, "Phe"], [2.1667, 2.4167, -54.0, "Eri"], [4.5, 5.0, -54.0, "Pic"], [15.05, 15.3333, -54.0, "Lup"], [8.45, 8.8333, -54.5, "Vel"], [6.1667, 6.5, -55.0, "Car"], [11.8333, 12.8333, -55.0, "Cen"], [14.1667, 15.05, -55.0, "Lup"], [15.05, 15.3333, -55.0, "Nor"], [4.0, 4.3333, -56.5, "Dor"], [8.8333, 11.0, -56.5, "Vel"], [11.0, 11.25, -56.5, "Cen"], [17.5, 18.0, -57.0, "Ara"], [18.0, 20.3333, -57.0, "Tel"], [22.0, 23.3333, -57.0, "Gru"], [3.2, 3.5, -57.5, "Hor"], [5.0, 5.5, -57.5, "Pic"], [6.5, 6.8333, -58.0, "Car"], [0.0, 1.3333, -58.5, "Phe"], [1.3333, 2.1667, -58.5, "Eri"], [23.3333, 24.0, -58.5, "Phe"], [4.3333, 4.5833, -59.0, "Dor"], [15.3333, 16.4208, -60.0, "Nor"], [20.3333, 21.3333, -60.0, "Ind"], [5.5, 6.0, -61.0, "Pic"], [15.1667, 15.3333, -61.0, "Cir"], [16.4208, 16.5833, -61.0, "Ara"], [14.9167, 15.1667, -63.5833, "Cir"], [16.5833, 16.75, -63.5833, "Ara"], [6.0, 6.8333, -64.0, "Pic"], [6.8333, 9.0333, -64.0, "Car"], [11.25, 11.8333, -64.0, "Cen"], [11.8333, 12.8333, -64.0, "Cru"], [12.8333, 14.5333, -64.0, "Cen"], [13.5, 13.6667, -65.0, "Cir"], [16.75, 16.8333, -65.0, "Ara"], [2.1667, 3.2, -67.5, "Hor"], [3.2, 4.5833, -67.5, "Ret"], [14.75, 14.9167, -67.5, "Cir"], [16.8333, 17.5, -67.5, "Ara"], [17.5, 18.0, -67.5, "Pav"], [22.0, 23.3333, -67.5, "Tuc"], [4.5833, 6.5833, -70.0, "Dor"], [13.6667, 14.75, -70.0, "Cir"], [14.75, 17.0, -70.0, "TrA"], [0.0, 1.3333, -75.0, "Tuc"], [3.5, 4.5833, -75.0, "Hyi"], [6.5833, 9.0333, -75.0, "Vol"], [9.0333, 11.25, -75.0, "Car"], [11.25, 13.6667, -75.0, "Mus"], [18.0, 21.3333, -75.0, "Pav"], [21.3333, 23.3333, -75.0, "Ind"], [23.3333, 24.0, -75.0, "Tuc"], [0.75, 1.3333, -76.0, "Tuc"], [0.0, 3.5, -82.5, "Hyi"], [7.6667, 13.6667, -82.5, "Cha"], [13.6667, 18.0, -82.5, "Aps"], [3.5, 7.6667, -85.0, "Men"], [0.0, 24.0, -90.0, "Oct"]];
ThothEphemeris.setIAU(IAU_BOUNDS);

var CON_NAMES = {
  And: "Andromeda", Ant: "Antlia", Aps: "Apus", Aql: "Aquila", Aqr: "Aquarius", Ara: "Ara",
  Ari: "Aries", Aur: "Auriga", Boo: "Bootes", Cae: "Caelum", Cam: "Camelopardalis", Cap: "Capricornus",
  Car: "Carina", Cas: "Cassiopeia", Cen: "Centaurus", Cep: "Cepheus", Cet: "Cetus", Cha: "Chamaeleon",
  Cir: "Circinus", CMa: "Canis Major", CMi: "Canis Minor", Cnc: "Cancer", Col: "Columba", Com: "Coma Berenices",
  CrA: "Corona Australis", CrB: "Corona Borealis", Crt: "Crater", Cru: "Crux", Crv: "Corvus", CVn: "Canes Venatici",
  Cyg: "Cygnus", Del: "Delphinus", Dor: "Dorado", Dra: "Draco", Equ: "Equuleus", Eri: "Eridanus",
  For: "Fornax", Gem: "Gemini", Gru: "Grus", Her: "Hercules", Hor: "Horologium", Hya: "Hydra",
  Hyi: "Hydrus", Ind: "Indus", Lac: "Lacerta", Leo: "Leo", Lep: "Lepus", Lib: "Libra",
  LMi: "Leo Minor", Lup: "Lupus", Lyn: "Lynx", Lyr: "Lyra", Men: "Mensa", Mic: "Microscopium",
  Mon: "Monoceros", Mus: "Musca", Nor: "Norma", Oct: "Octans", Oph: "Ophiuchus", Ori: "Orion",
  Pav: "Pavo", Peg: "Pegasus", Per: "Perseus", Phe: "Phoenix", Pic: "Pictor", PsA: "Piscis Austrinus",
  Psc: "Pisces", Pup: "Puppis", Pyx: "Pyxis", Ret: "Reticulum", Scl: "Sculptor", Sco: "Scorpius",
  Sct: "Scutum", Ser: "Serpens", Sex: "Sextans", Sge: "Sagitta", Sgr: "Sagittarius", Tau: "Taurus",
  Tel: "Telescopium", TrA: "Triangulum Australe", Tri: "Triangulum", Tuc: "Tucana", UMa: "Ursa Major",
  UMi: "Ursa Minor", Vel: "Vela", Vir: "Virgo", Vol: "Volans", Vul: "Vulpecula"
};
var PLANET_TRUMP = {
  Sun: "XIX · The Sun",
  Moon: "II · The High Priestess",
  Mercury: "I · The Magus",
  Venus: "III · The Empress",
  Mars: "XVI · The Tower",
  Jupiter: "X · Fortune",
  Saturn: "XXI · The Universe",
  Uranus: "No classical Thoth planetary trump",
  Neptune: "No classical Thoth planetary trump",
  Pluto: "No classical Thoth planetary trump"
};
var skyCache = { key: "", sky: null, arcs: null };
var liveTimer = 0;

function pad2(n) { return String(n).padStart(2, "0"); }

function toLocalInputValue(date) {
  return date.getFullYear() + "-" + pad2(date.getMonth() + 1) + "-" + pad2(date.getDate()) +
    "T" + pad2(date.getHours()) + ":" + pad2(date.getMinutes());
}

function currentSkyDate() {
  return state.liveNow ? new Date() : state.skyDate;
}

function ensureSky() {
  var date = currentSkyDate();
  var key = String(date.getTime()) + (state.liveNow ? "-live" : "");
  if (state.liveNow) key = String(Math.floor(date.getTime() / 60000));
  if (skyCache.key === key && skyCache.sky) return skyCache;
  skyCache = {
    key: key,
    date: date,
    sky: ThothEphemeris.skyAt(date),
    arcs: ThothEphemeris.iauEclipticArcs(date)
  };
  return skyCache;
}

function conName(abbr) {
  return CON_NAMES[abbr] || abbr;
}

function tropicalParts(lon) {
  var x = ThothEphemeris.norm360(lon);
  var sign = Math.floor(x / 30);
  var deg = x - sign * 30;
  var d = Math.floor(deg);
  var m = Math.round((deg - d) * 60);
  if (m === 60) { d += 1; m = 0; }
  if (d === 30) { d = 0; sign = (sign + 1) % 12; }
  var decan = Math.floor((x % 30) / 10) + 1;
  var row = DECANS.find(function (item) { return item.sign === sign && item.decan === decan; });
  return { sign: sign, deg: deg, d: d, m: m, decan: decan, row: row };
}

function formatTropical(lon) {
  var p = tropicalParts(lon);
  return p.d + "°" + pad2(p.m) + "′ " + SIGNS[p.sign].name;
}

function formatSpeed(speed) {
  var n = Math.abs(speed);
  return (speed < 0 ? "−" : "") + n.toFixed(3) + "°/day";
}

function pickPlanet(name) {
  var body = ensureSky().sky.find(function (b) { return b.name === name; });
  if (!body) return;
  var p = tropicalParts(body.lon);
  state.selectedPlanet = name;
  state.selectedSign = p.sign;
  state.selectedDecan = p.decan;
  render();
}

function setSkyDate(date, live) {
  state.liveNow = !!live;
  state.skyDate = date;
  skyCache.key = "";
  var input = document.getElementById("sky-when");
  if (input) input.value = toLocalInputValue(date);
  var nowBtn = document.getElementById("sky-now");
  if (nowBtn) nowBtn.setAttribute("aria-pressed", state.liveNow ? "true" : "false");
  render();
}

function planetLayout(sky) {
  var items = sky.map(function (b, i) {
    return { body: b, lon: b.lon, r: 0, i: i };
  }).sort(function (a, b) { return a.lon - b.lon; });
  var rings = state.ring === "iau" ? [400, 420, 440] : [392, 412, 432];
  items.forEach(function (item, idx) {
    var ring = 0;
    for (var j = 0; j < items.length; j++) {
      if (j === idx) continue;
      var prev = items[j];
      if (prev.ring === undefined) continue;
      var d = Math.abs(item.lon - prev.lon);
      if (d > 180) d = 360 - d;
      if (d < 11 && prev.ring === ring) ring += 1;
    }
    item.ring = Math.min(ring, rings.length - 1);
    item.r = rings[item.ring];
  });
  return items;
}

const SIGNS = [
  { name: "Aries", glyph: "♈", element: "Fire", suit: "Wands", modality: "Cardinal", trump: "IV · The Emperor" },
  { name: "Taurus", glyph: "♉", element: "Earth", suit: "Disks", modality: "Fixed", trump: "V · The Hierophant" },
  { name: "Gemini", glyph: "♊", element: "Air", suit: "Swords", modality: "Mutable", trump: "VI · The Lovers" },
  { name: "Cancer", glyph: "♋", element: "Water", suit: "Cups", modality: "Cardinal", trump: "VII · The Chariot" },
  { name: "Leo", glyph: "♌", element: "Fire", suit: "Wands", modality: "Fixed", trump: "XI · Lust" },
  { name: "Virgo", glyph: "♍", element: "Earth", suit: "Disks", modality: "Mutable", trump: "IX · The Hermit" },
  { name: "Libra", glyph: "♎", element: "Air", suit: "Swords", modality: "Cardinal", trump: "VIII · Adjustment" },
  { name: "Scorpio", glyph: "♏", element: "Water", suit: "Cups", modality: "Fixed", trump: "XIII · Death" },
  { name: "Sagittarius", glyph: "♐", element: "Fire", suit: "Wands", modality: "Mutable", trump: "XIV · Art" },
  { name: "Capricorn", glyph: "♑", element: "Earth", suit: "Disks", modality: "Cardinal", trump: "XV · The Devil" },
  { name: "Aquarius", glyph: "♒", element: "Air", suit: "Swords", modality: "Fixed", trump: "XVII · The Star" },
  { name: "Pisces", glyph: "♓", element: "Water", suit: "Cups", modality: "Mutable", trump: "XVIII · The Moon" },
];

const P = { Mars: "♂", Sun: "☉", Venus: "♀", Mercury: "☿", Moon: "☽", Saturn: "♄", Jupiter: "♃" };
const PLANETS = ["Mars", "Sun", "Venus", "Mercury", "Moon", "Saturn", "Jupiter"];

// Zodiacal order from 0° Aries; planet rulers follow the Chaldean cycle Mars → Sun → Venus → Mercury → Moon → Saturn → Jupiter.
const RAW = [
  [0, 1, "Mars", "2 of Wands", "Dominion"],
  [0, 2, "Sun", "3 of Wands", "Virtue"],
  [0, 3, "Venus", "4 of Wands", "Completion"],
  [1, 1, "Mercury", "5 of Disks", "Worry"],
  [1, 2, "Moon", "6 of Disks", "Success"],
  [1, 3, "Saturn", "7 of Disks", "Failure"],
  [2, 1, "Jupiter", "8 of Swords", "Interference"],
  [2, 2, "Mars", "9 of Swords", "Cruelty"],
  [2, 3, "Sun", "10 of Swords", "Ruin"],
  [3, 1, "Venus", "2 of Cups", "Love"],
  [3, 2, "Mercury", "3 of Cups", "Abundance"],
  [3, 3, "Moon", "4 of Cups", "Luxury"],
  [4, 1, "Saturn", "5 of Wands", "Strife"],
  [4, 2, "Jupiter", "6 of Wands", "Victory"],
  [4, 3, "Mars", "7 of Wands", "Valour"],
  [5, 1, "Sun", "8 of Disks", "Prudence"],
  [5, 2, "Venus", "9 of Disks", "Gain"],
  [5, 3, "Mercury", "10 of Disks", "Wealth"],
  [6, 1, "Moon", "2 of Swords", "Peace"],
  [6, 2, "Saturn", "3 of Swords", "Sorrow"],
  [6, 3, "Jupiter", "4 of Swords", "Truce"],
  [7, 1, "Mars", "5 of Cups", "Disappointment"],
  [7, 2, "Sun", "6 of Cups", "Pleasure"],
  [7, 3, "Venus", "7 of Cups", "Debauch"],
  [8, 1, "Mercury", "8 of Wands", "Swiftness"],
  [8, 2, "Moon", "9 of Wands", "Strength"],
  [8, 3, "Saturn", "10 of Wands", "Oppression"],
  [9, 1, "Jupiter", "2 of Disks", "Change"],
  [9, 2, "Mars", "3 of Disks", "Work"],
  [9, 3, "Sun", "4 of Disks", "Power"],
  [10, 1, "Venus", "5 of Swords", "Defeat"],
  [10, 2, "Mercury", "6 of Swords", "Science"],
  [10, 3, "Moon", "7 of Swords", "Futility"],
  [11, 1, "Saturn", "8 of Cups", "Indolence"],
  [11, 2, "Jupiter", "9 of Cups", "Happiness"],
  [11, 3, "Mars", "10 of Cups", "Satiety"],
];

const DECANS = RAW.map(function (row) {
  return { sign: row[0], decan: row[1], planet: row[2], planetGlyph: P[row[2]], card: row[3], title: row[4] };
});

const COURTS = [
  { card: "Knight of Wands", part: "Fire of Fire", from: 7, to: 8, span: "21st° Scorpio → 20th° Sagittarius" },
  { card: "Queen of Wands", part: "Water of Fire", from: 11, to: 0, span: "21st° Pisces → 20th° Aries" },
  { card: "Prince of Wands", part: "Air of Fire", from: 3, to: 4, span: "21st° Cancer → 20th° Leo" },
  { card: "Knight of Cups", part: "Fire of Water", from: 10, to: 11, span: "21st° Aquarius → 20th° Pisces" },
  { card: "Queen of Cups", part: "Water of Water", from: 2, to: 3, span: "21st° Gemini → 20th° Cancer" },
  { card: "Prince of Cups", part: "Air of Water", from: 6, to: 7, span: "21st° Libra → 20th° Scorpio" },
  { card: "Knight of Swords", part: "Fire of Air", from: 1, to: 2, span: "21st° Taurus → 20th° Gemini" },
  { card: "Queen of Swords", part: "Water of Air", from: 5, to: 6, span: "21st° Virgo → 20th° Libra" },
  { card: "Prince of Swords", part: "Air of Air", from: 9, to: 10, span: "21st° Capricorn → 20th° Aquarius" },
  { card: "Knight of Disks", part: "Fire of Earth", from: 4, to: 5, span: "21st° Leo → 20th° Virgo" },
  { card: "Queen of Disks", part: "Water of Earth", from: 8, to: 9, span: "21st° Sagittarius → 20th° Capricorn" },
  { card: "Prince of Disks", part: "Air of Earth", from: 0, to: 1, span: "21st° Aries → 20th° Taurus" },
];

const PRINCESSES = [
  ["Princess of Wands", "Earth of Fire", "Quadrant of the heavens about the North Pole; with the Ace of Wands, roughly Asia"],
  ["Princess of Cups", "Earth of Water", "Quadrant of the heavens about the North Pole; with the Ace of Cups, roughly the Pacific Ocean"],
  ["Princess of Swords", "Earth of Air", "Quadrant of the heavens about the North Pole; with the Ace of Swords, roughly the Americas"],
  ["Princess of Disks", "Earth of Earth", "Quadrant of the heavens about the North Pole; with the Ace of Disks, roughly Europe and Africa"],
];

const ACES = [
  ["Ace of Wands", "Root of Fire", "Root of the element of Fire; linked to the Princess of Wands"],
  ["Ace of Cups", "Root of Water", "Root of the element of Water; linked to the Princess of Cups"],
  ["Ace of Swords", "Root of Air", "Root of the element of Air; linked to the Princess of Swords"],
  ["Ace of Disks", "Root of Earth", "Root of the element of Earth; linked to the Princess of Disks"],
];

const TRUMPS = [
  { atu: "0", name: "The Fool", attribution: "Air", letter: "Aleph", category: "Element" },
  { atu: "I", name: "The Magus", attribution: "Mercury", letter: "Beth", category: "Planet", note: "Chapter headed “The Juggler”" },
  { atu: "II", name: "The High Priestess", attribution: "Moon", letter: "Gimel", category: "Planet" },
  { atu: "III", name: "The Empress", attribution: "Venus", letter: "Daleth", category: "Planet" },
  { atu: "IV", name: "The Emperor", attribution: "Aries", letter: "Tzaddi", category: "Sign", note: "Thoth exchange" },
  { atu: "V", name: "The Hierophant", attribution: "Taurus", letter: "Vau", category: "Sign" },
  { atu: "VI", name: "The Lovers", attribution: "Gemini", letter: "Zain", category: "Sign" },
  { atu: "VII", name: "The Chariot", attribution: "Cancer", letter: "Cheth", category: "Sign" },
  { atu: "VIII", name: "Adjustment", attribution: "Libra", letter: "Lamed", category: "Sign", note: "Thoth exchange" },
  { atu: "IX", name: "The Hermit", attribution: "Virgo", letter: "Yod", category: "Sign" },
  { atu: "X", name: "Fortune", attribution: "Jupiter", letter: "Kaph", category: "Planet" },
  { atu: "XI", name: "Lust", attribution: "Leo", letter: "Teth", category: "Sign", note: "Thoth exchange" },
  { atu: "XII", name: "The Hanged Man", attribution: "Water", letter: "Mem", category: "Element" },
  { atu: "XIII", name: "Death", attribution: "Scorpio", letter: "Nun", category: "Sign" },
  { atu: "XIV", name: "Art", attribution: "Sagittarius", letter: "Samekh", category: "Sign", note: "Letter from Equinox I.5" },
  { atu: "XV", name: "The Devil", attribution: "Capricorn", letter: "Ayin", category: "Sign" },
  { atu: "XVI", name: "The Tower", attribution: "Mars", letter: "Peh", category: "Planet" },
  { atu: "XVII", name: "The Star", attribution: "Aquarius", letter: "Heh", category: "Sign", note: "Thoth exchange" },
  { atu: "XVIII", name: "The Moon", attribution: "Pisces", letter: "Qoph", category: "Sign" },
  { atu: "XIX", name: "The Sun", attribution: "Sun", letter: "Resh", category: "Planet", note: "Letter by the double-letter series" },
  { atu: "XX", name: "The Aeon", attribution: "Fire and Spirit", letter: "Shin", category: "Element" },
  { atu: "XXI", name: "The Universe", attribution: "Saturn and Earth", letter: "Tau", category: "Planet" },
];

const DEG = ["0°–10°", "10°–20°", "20°–30°"];
const ORDINALS = ["1st decan", "2nd decan", "3rd decan"];

const state = {
  selectedSign: 0,
  selectedDecan: null,
  selectedPlanet: null,
  suit: "All",
  planet: "All",
  signFilter: "All",
  trumpCat: "All",
  ring: "tropical",
  liveNow: true,
  skyDate: new Date(),
};


var DECK = [];
var DECK_BY_ID = {};
var DECK_BY_SHORT = {};
var gallerySuit = "All";
var galleryQuery = "";
var galleryView = "portraits";
var modalCardId = null;
var modalReturnFocus = null;

var HEBREW = {
  Aleph: "א", Beth: "ב", Gimel: "ג", Daleth: "ד", Heh: "ה", Vau: "ו",
  Zain: "ז", Cheth: "ח", Teth: "ט", Yod: "י", Kaph: "כ", Lamed: "ל",
  Mem: "מ", Nun: "נ", Samekh: "ס", Ayin: "ע", Peh: "פ", Tzaddi: "צ",
  Qoph: "ק", Resh: "ר", Shin: "ש", Tau: "ת"
};
var SIGN_GLYPH = {
  Aries: "♈", Taurus: "♉", Gemini: "♊", Cancer: "♋", Leo: "♌", Virgo: "♍",
  Libra: "♎", Scorpio: "♏", Sagittarius: "♐", Capricorn: "♑", Aquarius: "♒", Pisces: "♓"
};
var PLANET_GLYPH = {
  Sun: "☉", Moon: "☽", Mercury: "☿", Venus: "♀", Mars: "♂", Jupiter: "♃", Saturn: "♄"
};
var ELEMENT_GLYPH = { Air: "△", Water: "▽", Fire: "🜂", Earth: "🜃", "Fire and Spirit": "ש", "Saturn and Earth": "ת" };

function assetUrl(path) {
  if (!path) return "";
  return path.charAt(0) === "." ? path : "./" + path.replace(/^\.\//, "");
}

function shortCardName(card) {
  if (!card) return "";
  if (card.suit === "Major Arcana") return card.card.replace(/^[0-9IVXLC]+\s+/, "");
  return card.card.split(" · ")[0];
}

function indexDeck(cards) {
  DECK = cards.slice();
  DECK_BY_ID = {};
  DECK_BY_SHORT = {};
  DECK.forEach(function (card) {
    DECK_BY_ID[card.id] = card;
    DECK_BY_SHORT[shortCardName(card)] = card;
    DECK_BY_SHORT[card.card] = card;
  });
}

function deckByName(name) {
  if (!name) return null;
  if (DECK_BY_SHORT[name]) return DECK_BY_SHORT[name];
  var stripped = String(name).replace(/^[0-9IVXLC]+ · /, "").replace(/^[0-9IVXLC]+\s+/, "");
  return DECK_BY_SHORT[stripped] || null;
}

function figureLabel(card) {
  if (!card) return "";
  if (card.status === "open") return "Open seat";
  return card.figure || "Open seat";
}

function trumpForCard(card) {
  if (!card || card.suit !== "Major Arcana") return null;
  var name = shortCardName(card);
  return TRUMPS.find(function (t) { return t.name === name; }) || null;
}

function decanForCard(card) {
  if (!card) return null;
  var short = shortCardName(card);
  return DECANS.find(function (d) { return d.card === short; }) || null;
}

function courtForCard(card) {
  if (!card) return null;
  return COURTS.find(function (c) { return c.card === card.card; }) || null;
}

function princessForCard(card) {
  if (!card) return null;
  return PRINCESSES.find(function (row) { return row[0] === card.card; }) || null;
}

function aceForCard(card) {
  if (!card) return null;
  return ACES.find(function (row) { return row[0] === card.card; }) || null;
}

function suitClass(card) {
  if (!card) return "suit-major";
  if (card.suit === "Major Arcana") return "suit-major";
  return "suit-" + card.suit.toLowerCase();
}

function elementForCard(card) {
  if (!card) return "";
  if (card.suit === "Wands") return "Fire";
  if (card.suit === "Cups") return "Water";
  if (card.suit === "Swords") return "Air";
  if (card.suit === "Disks") return "Earth";
  var trump = trumpForCard(card);
  if (!trump) return "";
      if (trump.category === "Element") return trump.attribution;
      if (trump.category === "Sign") {
        var sign = SIGNS.find(function (s) { return s.name === trump.attribution; });
        return sign ? sign.element : "";
      }
      return "";
}

function iauAlongArc(startLon, span) {
  var pack = ensureSky();
  var names = [];
  pack.arcs.forEach(function (arc) {
    var a0 = arc.start, a1 = arc.end;
    var b0 = startLon, b1 = startLon + span;
    function overlaps(x0, x1, y0, y1) { return x0 < y1 && y0 < x1; }
    if (overlaps(a0, a1, b0, Math.min(b1, 360)) || (b1 > 360 && overlaps(a0, a1, 0, b1 - 360))) {
      var label = conName(arc.con);
      if (names.indexOf(label) === -1) names.push(label);
    }
  });
  return names.join(", ");
}

function mappingFor(card) {
  var trump = trumpForCard(card);
  var decan = decanForCard(card);
  var court = courtForCard(card);
  var princess = princessForCard(card);
  var ace = aceForCard(card);
  var map = {
    planet: "",
    sign: "",
    decan: "",
    element: elementForCard(card),
    hebrew: "",
    iau: "",
    domain: "",
    glyphs: []
  };
  if (trump) {
    map.hebrew = trump.letter + (HEBREW[trump.letter] ? " " + HEBREW[trump.letter] : "");
    if (trump.category === "Planet") {
      map.planet = trump.attribution;
      var body = ensureSky().sky.find(function (b) { return b.name === trump.attribution; });
      if (body) map.iau = conName(body.constellation);
    } else if (trump.category === "Sign") {
      map.sign = trump.attribution;
      var si = SIGNS.findIndex(function (s) { return s.name === trump.attribution; });
      if (si >= 0) map.iau = iauAlongArc(si * 30, 30);
    } else {
      map.domain = trump.attribution;
    }
    if (HEBREW[trump.letter]) map.glyphs.push(HEBREW[trump.letter]);
    if (PLANET_GLYPH[trump.attribution]) map.glyphs.push(PLANET_GLYPH[trump.attribution]);
    if (SIGN_GLYPH[trump.attribution]) map.glyphs.push(SIGN_GLYPH[trump.attribution]);
  }
  if (decan) {
    var sign = SIGNS[decan.sign];
    map.planet = decan.planet;
    map.sign = sign.name;
    map.decan = ORDINALS[decan.decan - 1] + " · " + DEG[decan.decan - 1];
    map.element = sign.element;
    map.iau = iauAlongArc(decan.sign * 30 + (decan.decan - 1) * 10, 10);
    map.glyphs.push(decan.planetGlyph, sign.glyph);
  }
  if (court) {
    map.domain = court.span;
    map.element = court.part;
    var fromSign = SIGNS[court.from];
    var toSign = SIGNS[court.to];
    map.sign = fromSign.name + " → " + toSign.name;
    map.iau = iauAlongArc(court.from * 30 + 20, 30);
    map.glyphs.push(fromSign.glyph, toSign.glyph);
  }
  if (princess) {
    map.domain = princess[2];
    map.element = princess[1];
  }
  if (ace) {
    map.domain = ace[2];
    map.element = ace[1];
  }
  if (map.element && ELEMENT_GLYPH[map.element]) map.glyphs.push(ELEMENT_GLYPH[map.element]);
  return map;
}

function mappingLine(card) {
  var map = mappingFor(card);
      return [map.planet, map.sign, map.decan, map.element, map.domain && !map.planet && !map.sign ? map.domain : ""].filter(Boolean).join(" · ");
}

function dharmaEmblem() {
  var svg = svgEl("svg", { viewBox: "0 0 120 120", class: "card-emblem", "aria-hidden": "true" });
  svg.appendChild(svgEl("circle", { cx: "60", cy: "60", r: "54", fill: "#163a62", stroke: "#d4af61", "stroke-width": "3" }));
  svg.appendChild(svgEl("circle", { cx: "60", cy: "60", r: "22", fill: "none", stroke: "#f3e2b0", "stroke-width": "3" }));
  svg.appendChild(svgEl("circle", { cx: "60", cy: "60", r: "6", fill: "#f3e2b0" }));
  for (var i = 0; i < 8; i++) {
    var a = (i * 45 - 90) * Math.PI / 180;
    svg.appendChild(svgEl("line", {
      x1: String(60 + Math.cos(a) * 8),
      y1: String(60 + Math.sin(a) * 8),
      x2: String(60 + Math.cos(a) * 22),
      y2: String(60 + Math.sin(a) * 22),
      stroke: "#f3e2b0",
      "stroke-width": "2.4"
    }));
  }
  var cups = [[28, 86], [44, 92], [60, 96], [76, 92], [92, 86], [36, 74], [60, 78], [84, 74], [60, 64]];
  cups.forEach(function (pt) {
    svg.appendChild(svgEl("ellipse", { cx: String(pt[0]), cy: String(pt[1]), rx: "6", ry: "4", fill: "#d4af61" }));
    svg.appendChild(svgEl("path", {
      d: "M" + (pt[0] - 5) + " " + pt[1] + " Q" + pt[0] + " " + (pt[1] + 8) + " " + (pt[0] + 5) + " " + pt[1],
      fill: "none", stroke: "#f3e2b0", "stroke-width": "1.4"
    }));
  });
  svg.appendChild(svgEl("path", {
    d: "M60 28 C52 40 48 46 60 54 C72 46 68 40 60 28 Z",
    fill: "#e8b4c8", stroke: "#f3e2b0", "stroke-width": "1.2"
  }));
  return svg;
}

function wandsEmblem() {
  var svg = svgEl("svg", { viewBox: "0 0 120 120", class: "card-emblem", "aria-hidden": "true" });
  svg.appendChild(svgEl("rect", { x: "8", y: "8", width: "104", height: "104", rx: "8", fill: "#4a1a0a", stroke: "#d4af61", "stroke-width": "3" }));
  for (var i = 0; i < 8; i++) {
    var x = 22 + i * 10;
    var y = 28 + (i % 2) * 8;
    svg.appendChild(svgEl("line", {
      x1: String(x), y1: String(y + 62), x2: String(x + 18), y2: String(y),
      stroke: "#f0c36a", "stroke-width": "3.2", "stroke-linecap": "round"
    }));
    svg.appendChild(svgEl("circle", { cx: String(x + 18), cy: String(y), r: "2.4", fill: "#f6edd8" }));
  }
  return svg;
}

function portraitNode(card, sizeClass) {
  if (!card) return document.createTextNode("");
  if (card.id === "cups-09") {
    var emblem = document.createElement("span");
    emblem.className = "portrait-thumb emblem-thumb" + (sizeClass ? " " + sizeClass : "");
    emblem.setAttribute("aria-hidden", "true");
    emblem.appendChild(dharmaEmblem());
    return emblem;
  }
  if (card.status === "open" || !card.portrait) {
    var badge = document.createElement("span");
    badge.className = "open-badge" + (sizeClass ? " " + sizeClass : "");
    badge.textContent = "Open";
    badge.setAttribute("aria-hidden", "true");
    return badge;
  }
  var img = document.createElement("img");
  img.className = "portrait-thumb" + (sizeClass ? " " + sizeClass : "");
  img.src = assetUrl(card.portrait);
  img.alt = "";
  img.loading = "lazy";
  img.decoding = "async";
  img.width = 80;
  img.height = 80;
  return img;
}

function figureChip(card, options) {
  options = options || {};
  var btn = document.createElement("button");
  btn.type = "button";
  btn.className = "figure-chip" + (options.compact ? " compact" : "");
  btn.setAttribute("data-card-id", card.id);
  btn.setAttribute("aria-label", card.card + ", " + figureLabel(card));
  btn.appendChild(portraitNode(card, options.size));
  var text = document.createElement("span");
  text.className = "chip-text";
  var name = document.createElement("span");
  name.className = "chip-name";
  name.textContent = figureLabel(card);
  var seat = document.createElement("span");
  seat.className = "chip-card";
  seat.textContent = card.card;
  text.appendChild(name);
  text.appendChild(seat);
  btn.appendChild(text);
  btn.addEventListener("click", function (e) {
    e.stopPropagation();
    openCardModal(card.id, btn);
  });
  return btn;
}

function renderCssCard(card, lazy) {
  var map = mappingFor(card);
  var article = document.createElement("div");
  article.className = "thoth-card " + suitClass(card);
  article.setAttribute("data-card-face", card.id);
  var frame = document.createElement("div");
  frame.className = "thoth-card-frame";
  var head = document.createElement("div");
  head.className = "thoth-card-head";
  var rank = document.createElement("span");
  rank.className = "thoth-card-rank";
  rank.textContent = card.suit === "Major Arcana" ? card.rank : (card.rank === "Ace" ? "Ace" : card.rank);
  var glyphs = document.createElement("span");
  glyphs.className = "thoth-card-glyphs glyph";
  glyphs.textContent = map.glyphs.slice(0, 3).join(" ");
  head.appendChild(rank);
  head.appendChild(glyphs);
  var art = document.createElement("div");
  art.className = "thoth-card-art";
  if (card.id === "cups-09") {
    art.appendChild(dharmaEmblem());
  } else if (card.status === "open") {
    art.appendChild(wandsEmblem());
  } else if (card.portrait) {
    var img = document.createElement("img");
    img.src = assetUrl(card.portrait);
    img.alt = figureLabel(card);
    img.loading = lazy ? "lazy" : "eager";
    img.decoding = "async";
    art.appendChild(img);
  }
  var foot = document.createElement("div");
  foot.className = "thoth-card-foot";
  var title = document.createElement("div");
  title.className = "thoth-card-title";
  title.textContent = card.card.split(" · ")[0];
  var figure = document.createElement("div");
  figure.className = "thoth-card-figure";
  figure.textContent = figureLabel(card);
  var meta = document.createElement("div");
  meta.className = "thoth-card-map";
  meta.textContent = mappingLine(card);
  foot.appendChild(title);
  foot.appendChild(figure);
  if (meta.textContent) foot.appendChild(meta);
  frame.appendChild(head);
  frame.appendChild(art);
  frame.appendChild(foot);
  article.appendChild(frame);
  return article;
}

function renderCardFace(card, lazy) {
  if (card.plate) {
    var wrap = document.createElement("div");
    wrap.className = "thoth-card " + suitClass(card);
    wrap.setAttribute("data-card-face", card.id);
    var img = document.createElement("img");
    img.className = "thoth-card-plate";
    img.src = assetUrl(card.plate);
    img.alt = card.card + " · " + figureLabel(card);
    img.loading = lazy ? "lazy" : "eager";
    img.decoding = "async";
    wrap.appendChild(img);
    return wrap;
  }
  return renderCssCard(card, lazy);
}

function galleryMatches(card) {
  if (gallerySuit !== "All" && card.suit !== gallerySuit) return false;
  var q = galleryQuery.trim().toLowerCase();
  if (!q) return true;
  var map = mappingFor(card);
  var hay = [card.card, card.figure, card.suit, card.rank, map.planet, map.sign, map.decan, map.element, map.hebrew, card.bio]
    .filter(Boolean).join(" ").toLowerCase();
  return hay.indexOf(q) !== -1;
}

function renderGallery() {
  var grid = document.getElementById("gallery-grid");
  var meta = document.getElementById("gallery-meta");
  if (!grid || !meta) return;
  grid.textContent = "";
  grid.classList.toggle("plates-view", galleryView === "plates");
  if (!DECK.length) {
    meta.textContent = "The House XV deck could not be loaded.";
    return;
  }
  var shown = DECK.filter(galleryMatches);
  meta.textContent = "Showing " + shown.length + " of 78 cards" +
    (galleryView === "plates" ? " as full card plates." : " as portraits.");
  shown.forEach(function (card) {
    var btn = document.createElement("button");
    btn.type = "button";
    btn.className = "gallery-card";
    btn.setAttribute("data-card-id", card.id);
    btn.setAttribute("aria-label", card.card + ", " + figureLabel(card));
    if (galleryView === "plates") {
      btn.appendChild(renderCardFace(card, true));
    } else {
      btn.appendChild(portraitNode(card));
    }
    var kicker = document.createElement("div");
    kicker.className = "g-card";
    kicker.textContent = card.card;
    var figure = document.createElement("div");
    figure.className = "g-figure";
    figure.textContent = figureLabel(card);
    var map = document.createElement("div");
    map.className = "g-map";
    map.textContent = mappingLine(card);
    btn.appendChild(kicker);
    btn.appendChild(figure);
    if (map.textContent) btn.appendChild(map);
    btn.addEventListener("click", function () { openCardModal(card.id, btn); });
    grid.appendChild(btn);
  });
}

function fillModalMap(card) {
  var list = document.getElementById("card-modal-map");
  list.textContent = "";
  var map = mappingFor(card);
  addProp(list, "Seat", card.card);
  addProp(list, "Figure", figureLabel(card));
  if (card.status === "open" && card.open_note) addProp(list, "Open note", card.open_note);
  if (map.planet) addProp(list, "Planet", map.planet, PLANET_GLYPH[map.planet]);
  if (map.sign) addProp(list, "Sign", map.sign, SIGN_GLYPH[map.sign]);
  if (map.decan) addProp(list, "Decan", map.decan);
  if (map.element) addProp(list, "Element", map.element);
  if (map.hebrew) addProp(list, "Hebrew letter", map.hebrew);
  if (map.iau) addProp(list, "IAU constellation", map.iau);
  if (map.domain) addProp(list, "Domain", map.domain);
  addProp(list, "Plate", card.plate ? "Custom plate on file" : "Custom plate owed");
}

function renderModal() {
  var card = DECK_BY_ID[modalCardId];
  if (!card) return;
  var visual = document.getElementById("card-modal-visual");
  visual.textContent = "";
  visual.appendChild(renderCardFace(card, false));
  if (!card.plate) {
    var owed = document.createElement("p");
    owed.className = "plate-owed";
    owed.textContent = "Custom plate owed";
    visual.appendChild(owed);
  }
  var portraitWrap = document.getElementById("card-modal-portrait");
  portraitWrap.textContent = "";
  portraitWrap.appendChild(portraitNode(card, "lg"));
  var who = document.createElement("div");
  var strong = document.createElement("strong");
  strong.textContent = figureLabel(card);
  var sub = document.createElement("div");
  sub.textContent = card.card;
  who.appendChild(strong);
  who.appendChild(sub);
  portraitWrap.appendChild(who);
  document.getElementById("card-modal-title").textContent = card.card;
  document.getElementById("card-modal-seat").textContent = figureLabel(card) +
    (card.status === "open" ? " · seat open" : " · seated");
  fillModalMap(card);
  document.getElementById("card-modal-bio").textContent = card.bio || "";
}

function openCardModal(id, fromEl) {
  if (!DECK_BY_ID[id]) return;
  modalCardId = id;
  modalReturnFocus = fromEl || document.activeElement;
  var modal = document.getElementById("card-modal");
  modal.hidden = false;
  document.body.style.overflow = "hidden";
  renderModal();
  document.getElementById("card-modal-close").focus();
}

function closeCardModal() {
  var modal = document.getElementById("card-modal");
  if (!modal || modal.hidden) return;
  modal.hidden = true;
  document.body.style.overflow = "";
  modalCardId = null;
  if (modalReturnFocus && modalReturnFocus.focus) modalReturnFocus.focus();
}

function stepCardModal(delta) {
  if (!modalCardId || !DECK.length) return;
  var i = DECK.findIndex(function (c) { return c.id === modalCardId; });
  if (i < 0) return;
  modalCardId = DECK[(i + delta + DECK.length) % DECK.length].id;
  renderModal();
}

function bindGalleryAndModal() {
  var search = document.getElementById("gallery-search");
  if (search) {
    search.addEventListener("input", function (e) {
      galleryQuery = e.target.value;
      renderGallery();
    });
  }
  document.querySelectorAll("#gallery-suits button").forEach(function (btn) {
    btn.addEventListener("click", function () {
      gallerySuit = btn.getAttribute("data-suit");
      document.querySelectorAll("#gallery-suits button").forEach(function (other) {
        other.setAttribute("aria-pressed", other === btn ? "true" : "false");
      });
      renderGallery();
    });
  });
  var portraitsBtn = document.getElementById("view-portraits");
  var platesBtn = document.getElementById("view-plates");
  if (portraitsBtn && platesBtn) {
    portraitsBtn.addEventListener("click", function () {
      galleryView = "portraits";
      portraitsBtn.setAttribute("aria-pressed", "true");
      platesBtn.setAttribute("aria-pressed", "false");
      renderGallery();
    });
    platesBtn.addEventListener("click", function () {
      galleryView = "plates";
      portraitsBtn.setAttribute("aria-pressed", "false");
      platesBtn.setAttribute("aria-pressed", "true");
      renderGallery();
    });
  }
  document.getElementById("card-modal-close").addEventListener("click", closeCardModal);
  document.getElementById("card-modal-backdrop").addEventListener("click", closeCardModal);
  document.getElementById("card-prev").addEventListener("click", function () { stepCardModal(-1); });
  document.getElementById("card-next").addEventListener("click", function () { stepCardModal(1); });
  document.addEventListener("keydown", function (e) {
    var modal = document.getElementById("card-modal");
    if (!modal || modal.hidden) return;
    if (e.key === "Escape") closeCardModal();
    if (e.key === "ArrowLeft") stepCardModal(-1);
    if (e.key === "ArrowRight") stepCardModal(1);
  });
}

function appendFigureCell(tr, card) {
  var td = document.createElement("td");
  if (card) td.appendChild(figureChip(card, { compact: true }));
  tr.appendChild(td);
  return td;
}

function courtForDecan(sign, decan) {
  if (decan === 3) return COURTS.find(function (c) { return c.from === sign; });
  return COURTS.find(function (c) { return c.to === sign; });
}

function courtsForSign(sign) {
  return COURTS.filter(function (c) { return c.from === sign || c.to === sign; });
}

function polar(cx, cy, r, lon) {
  var a = ((lon - 90) * Math.PI) / 180;
  return [cx + r * Math.cos(a), cy + r * Math.sin(a)];
}

function sector(cx, cy, r0, r1, a0, a1) {
  var p0 = polar(cx, cy, r1, a0);
  var p1 = polar(cx, cy, r1, a1);
  var p2 = polar(cx, cy, r0, a1);
  var p3 = polar(cx, cy, r0, a0);
  return "M" + p0[0] + " " + p0[1] + " A" + r1 + " " + r1 + " 0 0 1 " + p1[0] + " " + p1[1] +
    " L" + p2[0] + " " + p2[1] + " A" + r0 + " " + r0 + " 0 0 0 " + p3[0] + " " + p3[1] + " Z";
}

function elementColor(element) {
  if (element === "Fire") return "var(--fire)";
  if (element === "Water") return "var(--water)";
  if (element === "Air") return "var(--air)";
  return "var(--earth)";
}

function matchesDecan(d) {
  var s = SIGNS[d.sign];
  if (state.suit !== "All" && s.suit !== state.suit) return false;
  if (state.planet !== "All" && d.planet !== state.planet) return false;
  if (state.signFilter !== "All" && s.name !== state.signFilter) return false;
  return true;
}

function svgEl(name, attrs) {
  var el = document.createElementNS("http://www.w3.org/2000/svg", name);
  Object.keys(attrs || {}).forEach(function (key) {
    el.setAttribute(key, attrs[key]);
  });
  return el;
}

function addText(parent, x, y, text, attrs) {
  var t = svgEl("text", Object.assign({
    x: String(x),
    y: String(y),
    "text-anchor": "middle",
  }, attrs || {}));
  t.textContent = text;
  parent.appendChild(t);
  return t;
}

var restoreFocus = false;
var wheelCenteredFor = 0;

function onActivate(el, fn) {
  el.addEventListener("pointerdown", function () { restoreFocus = false; });
  el.addEventListener("click", fn);
  el.addEventListener("keydown", function (e) {
    if (e.key === "Enter" || e.key === " ") {
      e.preventDefault();
      restoreFocus = true;
      fn();
    }
  });
}

function pick(sign, decan) {
  state.selectedSign = sign;
  state.selectedDecan = decan;
  state.selectedPlanet = null;
  render();
}

function renderWheel() {
  var wrap = document.getElementById("wheel-wrap");
  var focused = document.activeElement && document.activeElement.getAttribute("data-focus");
  wrap.textContent = "";

  var cx = 400, cy = 400;
  var rCourtIn = 162, rCourtOut = 206;
  var rIn = 216, rMid = 304, rOut = 342;
  var svg = svgEl("svg", {
    class: "wheel",
    viewBox: "-72 -60 944 920",
    role: "img",
    "aria-label": "Zodiac wheel of 36 decans with live planets",
  });
  var skyPack = ensureSky();
  var iauMode = state.ring === "iau";

  var filtering = state.suit !== "All" || state.planet !== "All" || state.signFilter !== "All";

  COURTS.forEach(function (c) {
    var a0 = c.from * 30 + 20;
    var a1 = a0 + 30;
    var active = false;
    if (state.selectedDecan === null) {
      active = c.from === state.selectedSign || c.to === state.selectedSign;
    } else {
      var over = courtForDecan(state.selectedSign, state.selectedDecan);
      active = !!(over && over.card === c.card);
    }
    var seatedCourt = deckByName(c.card);
    var g = svgEl("g", {
      class: "hit court-hit",
      role: "button",
      tabindex: "0",
      "data-focus": "court-" + c.card.replace(/\s+/g, "-"),
      "aria-label": c.card + (seatedCourt ? ", " + figureLabel(seatedCourt) : ""),
      "aria-pressed": active ? "true" : "false",
    });
    g.appendChild(svgEl("path", {
      d: sector(cx, cy, rCourtIn, rCourtOut, a0 + 0.45, a1 - 0.45),
      fill: active ? "var(--court-active)" : "var(--court-fill)",
      stroke: active ? "var(--accent)" : "var(--border)",
      "stroke-width": active ? "2" : "1",
    }));
    var mid = polar(cx, cy, (rCourtIn + rCourtOut) / 2, a0 + 15);
    var rank = c.card.split(" ")[0];
    var suit = c.card.split(" ")[2];
    addText(g, mid[0], mid[1] - 3, rank, { "font-size": "12", fill: "var(--text)" });
    addText(g, mid[0], mid[1] + 12, suit, { "font-size": "11", fill: "var(--text-secondary)" });
    onActivate(g, function () {
      if (seatedCourt) openCardModal(seatedCourt.id);
    });
    svg.appendChild(g);
  });

  DECANS.forEach(function (d, i) {
    var s = SIGNS[d.sign];
    var lon = d.sign * 30 + (d.decan - 1) * 10;
    var isSel = d.sign === state.selectedSign && (state.selectedDecan === null || state.selectedDecan === d.decan);
    var dim = filtering && !matchesDecan(d);
    var g = svgEl("g", {
      class: "hit" + (dim ? " dim" : ""),
      role: "button",
      tabindex: "0",
      "data-focus": "decan-" + i,
      "aria-label": s.name + " " + ORDINALS[d.decan - 1] + ", " + d.planet + ", " + d.card + " " + d.title,
      "aria-pressed": isSel ? "true" : "false",
    });
    g.appendChild(svgEl("path", {
      d: sector(cx, cy, rIn, rMid, lon + 0.35, lon + 10 - 0.35),
      fill: elementColor(s.element),
      "fill-opacity": isSel ? "0.55" : "0.18",
      stroke: isSel ? "var(--text)" : "var(--border)",
      "stroke-width": isSel ? "2.4" : "1",
    }));
    var glyphAt = polar(cx, cy, rIn + 16, lon + 5);
    var cardAt = polar(cx, cy, rMid - 28, lon + 5);
    addText(g, glyphAt[0], glyphAt[1] + 5, d.planetGlyph, { class: "glyph", "font-size": "16", fill: "var(--text)" });
    addText(g, cardAt[0], cardAt[1] - 2, d.card.split(" ")[0], { "font-size": "13", "font-weight": "650", fill: "var(--text)" });
    addText(g, cardAt[0], cardAt[1] + 11, s.suit, { "font-size": "9", fill: "var(--text-secondary)" });
    onActivate(g, function () { pick(d.sign, d.decan); });
    svg.appendChild(g);
  });

  SIGNS.forEach(function (s, i) {
    var a0 = i * 30;
    var isSel = i === state.selectedSign;
    var dim = state.signFilter !== "All" && state.signFilter !== s.name ? true : (state.suit !== "All" && s.suit !== state.suit);
    var g = svgEl("g");
    var hit = svgEl("g", {
      class: "hit" + (dim ? " sign-dim" : ""),
      role: "button",
      tabindex: "0",
      "data-focus": "sign-" + i,
      "aria-label": s.name + ", " + s.trump,
      "aria-pressed": isSel && state.selectedDecan === null ? "true" : "false",
    });
    hit.appendChild(svgEl("path", {
      d: sector(cx, cy, rMid, rOut, a0 + 0.35, a0 + 30 - 0.35),
      fill: elementColor(s.element),
      "fill-opacity": isSel ? "0.5" : "0.14",
      stroke: isSel ? "var(--text)" : "var(--border)",
      "stroke-width": isSel ? "2.4" : "1",
    }));
    var glyphAt = polar(cx, cy, (rMid + rOut) / 2 + 1, a0 + 15);
    addText(hit, glyphAt[0], glyphAt[1] + 8, s.glyph, { class: "glyph", "font-size": "22", fill: "var(--text)" });
    onActivate(hit, function () { pick(i, null); });
    g.appendChild(hit);
    if (!iauMode) {
      var nameAt = polar(cx, cy, rOut + 32, a0 + 15);
      addText(g, nameAt[0], nameAt[1] + 4, s.name, {
        class: "sign-name",
        "font-size": "13",
        fill: isSel ? "var(--text)" : "var(--text-secondary)",
        "font-weight": isSel ? "650" : "400",
      });
    }
    svg.appendChild(g);
  });

  var rIauIn = 348, rIauOut = 376;
  if (iauMode) skyPack.arcs.forEach(function (arc) {
    var span = arc.end - arc.start;
    if (span <= 0) return;
    var g = svgEl("g");
    g.appendChild(svgEl("path", {
      d: sector(cx, cy, rIauIn, rIauOut, arc.start + 0.25, arc.end - 0.25),
      fill: "var(--accent-soft)",
      "fill-opacity": "0.95",
      stroke: "var(--accent)",
      "stroke-width": "1.6",
    }));
    if (span >= 6) {
      var mid = polar(cx, cy, (rIauIn + rIauOut) / 2, arc.start + span / 2);
      addText(g, mid[0], mid[1] + 4, arc.con, {
        class: "iau-name",
        "font-size": "12",
        fill: "var(--text)",
        "font-weight": "650",
      });
    }
    svg.appendChild(g);
  });

  planetLayout(skyPack.sky).forEach(function (item) {
    var b = item.body;
    var selected = state.selectedPlanet === b.name;
    var g = svgEl("g", {
      class: "hit planet-hit",
      role: "button",
      tabindex: "0",
      "data-focus": "planet-" + b.name,
      "aria-label": b.name + " in " + conName(b.constellation) + ", " + formatTropical(b.lon) + (b.retrograde ? ", retrograde" : ", direct"),
      "aria-pressed": selected ? "true" : "false",
    });
    var tick0 = polar(cx, cy, (iauMode ? rIauOut : rOut) + 2, b.lon);
    var tick1 = polar(cx, cy, item.r - 10, b.lon);
    g.appendChild(svgEl("line", {
      x1: String(tick0[0]), y1: String(tick0[1]),
      x2: String(tick1[0]), y2: String(tick1[1]),
      stroke: b.retrograde ? "var(--accent)" : "var(--border-strong)",
      "stroke-width": selected ? "2.2" : "1.2",
    }));
    var mark = polar(cx, cy, item.r, b.lon);
    g.appendChild(svgEl("circle", {
      cx: String(mark[0]),
      cy: String(mark[1]),
      r: selected ? "13" : "11",
      fill: selected ? "var(--accent-soft)" : "var(--bg-elev)",
      stroke: b.retrograde ? "var(--accent)" : "var(--text)",
      "stroke-width": selected ? "2.4" : "1.4",
    }));
    addText(g, mark[0], mark[1] + 5, b.glyph, {
      class: "glyph planet-glyph",
      "font-size": "16",
      fill: "var(--text)",
    });
    if (b.retrograde) {
      addText(g, mark[0] + 12, mark[1] - 8, "℞", {
        "font-size": "11",
        fill: "var(--accent-text)",
        "font-weight": "700",
      });
    }
    onActivate(g, function () { pickPlanet(b.name); });
    svg.appendChild(g);
  });

  svg.appendChild(svgEl("circle", {
    cx: String(cx),
    cy: String(cy),
    r: String(rCourtIn - 8),
    fill: "var(--wheel-hub)",
    stroke: "var(--border)",
  }));
  var sign = SIGNS[state.selectedSign];
  addText(svg, cx, cy - 24, sign.name, { "font-size": "18", "font-weight": "650", fill: "var(--text)" });
  addText(svg, cx, cy - 2, sign.trump, { "font-size": "13", fill: "var(--text-secondary)" });
  addText(svg, cx, cy + 18, state.selectedDecan === null ? "All three decans" : ORDINALS[state.selectedDecan - 1] + " · " + DEG[state.selectedDecan - 1], { "font-size": "13", fill: "var(--text-secondary)" });
  addText(svg, cx, cy + 38, iauMode ? "Outer band: IAU constellations" : "Inner ring: court cards", { "font-size": "12", fill: "var(--text-tertiary)" });

  wrap.appendChild(svg);
  if (focused && restoreFocus) {
    var again = wrap.querySelector('[data-focus="' + focused + '"]');
    if (again) again.focus();
  }
  if (wrap.scrollWidth > wrap.clientWidth + 1 && wheelCenteredFor !== wrap.clientWidth) {
    wrap.scrollLeft = (wrap.scrollWidth - wrap.clientWidth) / 2;
    wheelCenteredFor = wrap.clientWidth;
  }
}

function renderSignStrip() {
  var strip = document.getElementById("sign-strip");
  strip.textContent = "";
  SIGNS.forEach(function (s, i) {
    var btn = document.createElement("button");
    btn.type = "button";
    var mark = document.createElement("span");
    mark.className = "glyph";
    mark.textContent = s.glyph;
    btn.appendChild(mark);
    btn.appendChild(document.createTextNode(" " + s.name));
    btn.setAttribute("aria-pressed", i === state.selectedSign ? "true" : "false");
    btn.addEventListener("click", function () { pick(i, null); });
    strip.appendChild(btn);
  });
}

function addProp(list, label, value, glyph) {
  var row = document.createElement("div");
  row.className = "prop";
  var dt = document.createElement("dt");
  dt.textContent = label;
  var dd = document.createElement("dd");
  if (glyph) {
    var mark = document.createElement("span");
    mark.className = "glyph";
    mark.textContent = glyph;
    dd.appendChild(mark);
    dd.appendChild(document.createTextNode(" " + value));
  } else {
    dd.textContent = value;
  }
  row.appendChild(dt);
  row.appendChild(dd);
  list.appendChild(row);
}


function renderPlanetDetails(body) {
  var p = tropicalParts(body.lon);
  var title = document.getElementById("detail-title");
  title.textContent = "";
  var titleGlyph = document.createElement("span");
  titleGlyph.className = "glyph";
  titleGlyph.textContent = body.glyph;
  title.appendChild(titleGlyph);
  title.appendChild(document.createTextNode(" " + body.name));
  if (body.retrograde) {
    var badge = document.createElement("span");
    badge.className = "rx-badge";
    badge.textContent = "℞";
    title.appendChild(badge);
  }
  document.getElementById("detail-sub").textContent =
    conName(body.constellation) + " · " + formatTropical(body.lon) + " · " + (body.retrograde ? "Retrograde" : "Direct");
  var figures = document.getElementById("detail-figures");
  if (figures) {
    figures.textContent = "";
    var decanCard = deckByName(p.row.card);
    var signTrump = deckByName(SIGNS[p.sign].trump);
    var planetTrump = deckByName(PLANET_TRUMP[body.name]);
    if (decanCard) figures.appendChild(figureChip(decanCard));
    if (signTrump) figures.appendChild(figureChip(signTrump));
    if (planetTrump) figures.appendChild(figureChip(planetTrump));
  }
  var list = document.getElementById("detail-list");
  list.textContent = "";
  addProp(list, "IAU constellation", conName(body.constellation) + " (" + body.constellation + ")");
  if (body.constellation !== body.eclipticConstellation) {
    addProp(list, "Ecliptic at this longitude", conName(body.eclipticConstellation) + " — the body is off the ecliptic");
  }
  addProp(list, "Tropical position", formatTropical(body.lon) + " · " + body.lon.toFixed(2) + "°", SIGNS[p.sign].glyph);
  addProp(list, "Thoth sign trump", SIGNS[p.sign].trump);
  addProp(list, "Thoth decan", ORDINALS[p.decan - 1] + " · " + p.row.card + " · " + p.row.title, p.row.planetGlyph);
  addProp(list, "Planetary trump", PLANET_TRUMP[body.name]);
  addProp(list, "Motion", body.retrograde ? "Retrograde ℞" : "Direct");
  addProp(list, "Speed", formatSpeed(body.speed));
  addProp(list, "Ecliptic latitude", body.lat.toFixed(2) + "°");
}

function renderDetails() {
  var figures = document.getElementById("detail-figures");
  if (figures) figures.textContent = "";
  if (state.selectedPlanet) {
    var chosen = ensureSky().sky.find(function (b) { return b.name === state.selectedPlanet; });
    if (chosen) {
      renderPlanetDetails(chosen);
      return;
    }
  }
  var sign = SIGNS[state.selectedSign];
  var signDecans = DECANS.filter(function (d) { return d.sign === state.selectedSign; });
  var shown = state.selectedDecan === null ? signDecans : signDecans.filter(function (d) { return d.decan === state.selectedDecan; });
  var courtLines = state.selectedDecan === null
    ? courtsForSign(state.selectedSign).map(function (c) { return c.card + " (" + c.span + ")"; })
    : [ (function () {
        var c = courtForDecan(state.selectedSign, state.selectedDecan);
        return c ? c.card + " (" + c.span + ")" : "";
      })() ];

  var title = document.getElementById("detail-title");
  title.textContent = "";
  var titleGlyph = document.createElement("span");
  titleGlyph.className = "glyph";
  titleGlyph.textContent = sign.glyph;
  title.appendChild(titleGlyph);
  title.appendChild(document.createTextNode(" " + sign.name));
  document.getElementById("detail-sub").textContent = sign.modality + " · " + sign.element + " · " + sign.suit;
  if (figures) {
    var trumpCard = deckByName(sign.trump);
    if (trumpCard) figures.appendChild(figureChip(trumpCard));
    shown.forEach(function (d) {
      var card = deckByName(d.card);
      if (card) figures.appendChild(figureChip(card));
    });
    var courts = state.selectedDecan === null
      ? courtsForSign(state.selectedSign)
      : [courtForDecan(state.selectedSign, state.selectedDecan)].filter(Boolean);
    courts.forEach(function (c) {
      var card = deckByName(c.card);
      if (card) figures.appendChild(figureChip(card));
    });
  }
  var list = document.getElementById("detail-list");
  list.textContent = "";
  addProp(list, "Sign", sign.name + " · " + sign.modality + " · " + sign.element, sign.glyph);
  addProp(list, "Trump", sign.trump);
  addProp(list, "Suit", sign.suit);
  shown.forEach(function (d) {
    var seated = deckByName(d.card);
    addProp(list, ORDINALS[d.decan - 1] + " " + DEG[d.decan - 1], d.planet + " · " + d.card + " · " + d.title + (seated ? " · " + figureLabel(seated) : ""), d.planetGlyph);
  });
  addProp(list, state.selectedDecan === null ? "Court cards over this sign" : "Court card over this decan", courtLines.join("; "));
}

function renderDecanTable() {
  var filtered = DECANS.filter(matchesDecan);
  document.getElementById("decan-caption").textContent =
    "Showing " + filtered.length + " of 36 decans, in zodiacal order from 0° Aries. Highlighted rows are the current wheel selection.";
  var tbody = document.querySelector("#decan-table tbody");
  tbody.textContent = "";
  filtered.forEach(function (d) {
    var s = SIGNS[d.sign];
    var c = courtForDecan(d.sign, d.decan);
    var seated = deckByName(d.card);
    var isSel = d.sign === state.selectedSign && (state.selectedDecan === null || d.decan === state.selectedDecan);
    var tr = document.createElement("tr");
    if (isSel) tr.className = "selected";
    var cells = [
      { glyph: s.glyph, text: (isSel ? "▸ " : "") + s.name },
      { text: DEG[d.decan - 1] },
      { text: s.element + " · " + s.suit },
      { text: s.modality },
      { glyph: d.planetGlyph, text: d.planet },
      { text: d.card },
      { text: d.title },
    ];
    cells.forEach(function (cell) {
      var td = document.createElement("td");
      if (cell.glyph) {
        var mark = document.createElement("span");
        mark.className = "glyph";
        mark.textContent = cell.glyph;
        td.appendChild(mark);
        td.appendChild(document.createTextNode(" " + cell.text));
      } else {
        td.textContent = cell.text;
      }
      tr.appendChild(td);
    });
    appendFigureCell(tr, seated);
    var courtTd = document.createElement("td");
    if (c) {
      var courtCard = deckByName(c.card);
      if (courtCard) courtTd.appendChild(figureChip(courtCard, { compact: true }));
      else courtTd.textContent = c.card;
    }
    tr.appendChild(courtTd);
    tr.addEventListener("click", function () { pick(d.sign, d.decan); });
    tbody.appendChild(tr);
  });
}

function categoryLabel(category) {
  if (category === "Element") return "Element (Mother letter)";
  if (category === "Planet") return "Planet (double letter)";
  return "Zodiac sign (single letter)";
}

function renderTrumpTable() {
  var tbody = document.querySelector("#trump-table tbody");
  tbody.textContent = "";
  TRUMPS.filter(function (t) { return state.trumpCat === "All" || t.category === state.trumpCat; }).forEach(function (t) {
    var tr = document.createElement("tr");
    var seated = deckByName(t.name);
    [t.atu, t.name].forEach(function (value) {
      var td = document.createElement("td");
      td.textContent = value;
      tr.appendChild(td);
    });
    appendFigureCell(tr, seated);
    [t.attribution, t.letter, categoryLabel(t.category), t.note || ""].forEach(function (value) {
      var td = document.createElement("td");
      td.textContent = value;
      tr.appendChild(td);
    });
    tr.addEventListener("click", function () {
      if (seated) openCardModal(seated.id, tr);
    });
    tbody.appendChild(tr);
  });
}

function renderCourtTable() {
  var tbody = document.querySelector("#court-table tbody");
  tbody.textContent = "";
  var rows = COURTS.map(function (c) { return [c.card, c.part, c.span]; })
    .concat(PRINCESSES)
    .concat(ACES);
  rows.forEach(function (row) {
    var tr = document.createElement("tr");
    var seated = deckByName(row[0]);
    var cardTd = document.createElement("td");
    cardTd.textContent = row[0];
    tr.appendChild(cardTd);
    appendFigureCell(tr, seated);
    [row[1], row[2]].forEach(function (value) {
      var td = document.createElement("td");
      td.textContent = value;
      tr.appendChild(td);
    });
    tr.addEventListener("click", function () {
      if (seated) openCardModal(seated.id, tr);
    });
    tbody.appendChild(tr);
  });
}

function renderSkyTable() {
  var pack = ensureSky();
  var date = pack.date;
  var retro = pack.sky.filter(function (b) { return b.retrograde; }).map(function (b) { return b.name; });
  document.getElementById("sky-meta").textContent =
    (state.liveNow ? "Live sky · " : "Sky for ") +
    date.toLocaleString() +
    " · local time. " +
    (retro.length ? "Retrograde now: " + retro.join(", ") + "." : "No planet is retrograde at this moment.");
  var tbody = document.querySelector("#sky-table tbody");
  tbody.textContent = "";
  pack.sky.forEach(function (b) {
    var p = tropicalParts(b.lon);
    var tr = document.createElement("tr");
    if (b.retrograde) tr.className = "retro";
    if (state.selectedPlanet === b.name) tr.className += (tr.className ? " " : "") + "selected";
    var motion = document.createElement("td");
    motion.textContent = b.retrograde ? "Retrograde" : "Direct";
    if (b.retrograde) {
      var badge = document.createElement("span");
      badge.className = "rx-badge";
      badge.textContent = "℞";
      motion.appendChild(badge);
    }
    var cells = [
      { glyph: b.glyph, text: b.name },
      { text: conName(b.constellation) },
      { glyph: SIGNS[p.sign].glyph, text: formatTropical(b.lon) },
    ];
    cells.forEach(function (cell) {
      var td = document.createElement("td");
      if (cell.glyph) {
        var mark = document.createElement("span");
        mark.className = "glyph";
        mark.textContent = cell.glyph;
        td.appendChild(mark);
        td.appendChild(document.createTextNode(" " + cell.text));
      } else {
        td.textContent = cell.text;
      }
      tr.appendChild(td);
    });
    var cardTd = document.createElement("td");
    var seated = deckByName(p.row.card);
    if (seated) cardTd.appendChild(figureChip(seated));
    else cardTd.textContent = p.row.card + " · " + p.row.title;
    tr.appendChild(cardTd);
    tr.appendChild(motion);
    var speed = document.createElement("td");
    speed.textContent = formatSpeed(b.speed);
    tr.appendChild(speed);
    tr.addEventListener("click", function () { pickPlanet(b.name); });
    tbody.appendChild(tr);
  });
}

function renderPlanetStrip() {
  var strip = document.getElementById("planet-strip");
  if (!strip) return;
  strip.textContent = "";
  ensureSky().sky.forEach(function (b) {
    var btn = document.createElement("button");
    btn.type = "button";
    var mark = document.createElement("span");
    mark.className = "glyph";
    mark.textContent = b.glyph;
    btn.appendChild(mark);
    btn.appendChild(document.createTextNode(" " + b.name + (b.retrograde ? " ℞" : "")));
    btn.setAttribute("aria-pressed", state.selectedPlanet === b.name ? "true" : "false");
    btn.addEventListener("click", function () { pickPlanet(b.name); });
    strip.appendChild(btn);
  });
}

function render() {
  renderWheel();
  renderSignStrip();
  renderPlanetStrip();
  renderDetails();
  renderSkyTable();
  renderDecanTable();
  renderTrumpTable();
  renderCourtTable();
}

function fillSelect(select, options) {
  options.forEach(function (opt) {
    var o = document.createElement("option");
    o.value = opt.value;
    o.textContent = opt.label;
    select.appendChild(o);
  });
}

function currentTheme() {
  return document.documentElement.getAttribute("data-theme") === "dark" ? "dark" : "light";
}

function applyTheme(theme, persist) {
  document.documentElement.setAttribute("data-theme", theme);
  var btn = document.getElementById("theme-toggle");
  var dark = theme === "dark";
  btn.textContent = dark ? "Light mode" : "Dark mode";
  btn.setAttribute("aria-pressed", dark ? "true" : "false");
  if (persist) {
    try { localStorage.setItem("thoth-theme", theme); } catch (e) {}
  }
}

function init() {
  fillSelect(document.getElementById("planet-filter"), [{ value: "All", label: "All planets" }].concat(PLANETS.map(function (p) {
    return { value: p, label: P[p] + " " + p };
  })));
  fillSelect(document.getElementById("sign-filter"), [{ value: "All", label: "All signs" }].concat(SIGNS.map(function (s) {
    return { value: s.name, label: s.glyph + " " + s.name };
  })));

  document.getElementById("suit-filter").addEventListener("change", function (e) {
    state.suit = e.target.value;
    render();
  });
  document.getElementById("planet-filter").addEventListener("change", function (e) {
    state.planet = e.target.value;
    render();
  });
  document.getElementById("sign-filter").addEventListener("change", function (e) {
    state.signFilter = e.target.value;
    var i = SIGNS.findIndex(function (s) { return s.name === e.target.value; });
    if (i >= 0) {
      state.selectedSign = i;
      state.selectedDecan = null;
    }
    render();
  });
  document.getElementById("reset-filters").addEventListener("click", function () {
    state.suit = "All";
    state.planet = "All";
    state.signFilter = "All";
    document.getElementById("suit-filter").value = "All";
    document.getElementById("planet-filter").value = "All";
    document.getElementById("sign-filter").value = "All";
    render();
  });
  document.getElementById("trump-filter").addEventListener("change", function (e) {
    state.trumpCat = e.target.value;
    renderTrumpTable();
  });
  document.getElementById("theme-toggle").addEventListener("click", function () {
    applyTheme(currentTheme() === "dark" ? "light" : "dark", true);
  });

  bindGalleryAndModal();
  renderGallery();


  document.getElementById("sky-now").addEventListener("click", function () {
    setSkyDate(new Date(), true);
  });
  document.getElementById("sky-apply").addEventListener("click", function () {
    var raw = document.getElementById("sky-when").value;
    if (!raw) return;
    setSkyDate(new Date(raw), false);
  });
  document.getElementById("sky-when").addEventListener("change", function (e) {
    if (!e.target.value) return;
    setSkyDate(new Date(e.target.value), false);
  });
  document.getElementById("ring-tropical").addEventListener("click", function () {
    state.ring = "tropical";
    document.getElementById("ring-tropical").setAttribute("aria-pressed", "true");
    document.getElementById("ring-iau").setAttribute("aria-pressed", "false");
    render();
  });
  document.getElementById("ring-iau").addEventListener("click", function () {
    state.ring = "iau";
    document.getElementById("ring-tropical").setAttribute("aria-pressed", "false");
    document.getElementById("ring-iau").setAttribute("aria-pressed", "true");
    render();
  });
  document.getElementById("sky-when").value = toLocalInputValue(new Date());
  if (liveTimer) clearInterval(liveTimer);
  liveTimer = setInterval(function () {
    if (state.liveNow) {
      state.skyDate = new Date();
      document.getElementById("sky-when").value = toLocalInputValue(state.skyDate);
      skyCache.key = "";
      render();
    }
  }, 60000);

  applyTheme(currentTheme(), false);
  try {
    var media = window.matchMedia("(prefers-color-scheme: dark)");
    var onChange = function () {
      var saved = null;
      try { saved = localStorage.getItem("thoth-theme"); } catch (e) {}
      if (saved !== "light" && saved !== "dark") applyTheme(media.matches ? "dark" : "light", false);
    };
    if (media.addEventListener) media.addEventListener("change", onChange);
    else if (media.addListener) media.addListener(onChange);
  } catch (e) {}

  render();
}

function boot() {
  fetch("./deck.json")
    .then(function (res) {
      if (!res.ok) throw new Error("deck.json " + res.status);
      return res.json();
    })
    .then(function (cards) {
      if (!Array.isArray(cards) || cards.length !== 78) throw new Error("expected 78 cards");
      indexDeck(cards);
      init();
    })
    .catch(function (err) {
      console.error(err);
      var meta = document.getElementById("gallery-meta");
      if (meta) meta.textContent = "The House XV deck could not be loaded.";
      init();
    });
}

boot();
  
