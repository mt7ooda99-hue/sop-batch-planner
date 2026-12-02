/* Schoenite -> SOP batch planner: calculation engine.
   Pure functions, no DOM. Usable from the page and from node for tests. */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.SOPCalc = factory();
})(typeof self !== 'undefined' ? self : this, function () {

  var MW = {
    SO4: 96.06, CO3: 60.01, HCO3: 61.02, Ca: 40.08, Na: 22.99, Mg: 24.31,
    K: 39.10, Cl: 35.45, Br: 79.90,
    CaCO3: 100.09, MgCO3: 84.31, CaSO4: 136.14, Ca_HCO3_2: 162.12,
    Na2CO3: 106.00, K2SO4: 174.26, Na2SO4: 142.04, MgSO4: 120.37,
    KCl: 74.55, NaCl: 58.44, MgCl2: 95.21, MgBr2: 184.12,
    Mg_HCO3_2: 146.34, K2CO3: 138.20
  };

  var IONS = ['Ca', 'Mg', 'SO4', 'Cl', 'Na', 'K', 'CO3', 'Br', 'HCO3'];

  function num(v, d) {
    var n = parseFloat(v);
    return isNaN(n) ? (d || 0) : n;
  }

  /* 1. Hypothetical salt assembly from the dry-ion assay, in the fixed order
        MgSO4 -> K2SO4 -> KCl -> MgCl2 -> NaCl, then the traces. */
  function assembleSalts(assay) {
    var rem = {}, i;
    for (i = 0; i < IONS.length; i++) rem[IONS[i]] = num(assay[IONS[i]]);

    var salts = { MgSO4: 0, K2SO4: 0, KCl: 0, MgCl2: 0, NaCl: 0, CaSO4: 0, Na2SO4: 0, CaCO3: 0 };
    var usage = {
      K: { KCl: 0, K2SO4: 0 }, Na: { NaCl: 0, Na2SO4: 0 },
      Mg: { MgSO4: 0, MgCl2: 0 }, Cl: { KCl: 0, MgCl2: 0, NaCl: 0 },
      SO4: { MgSO4: 0, K2SO4: 0, CaSO4: 0, Na2SO4: 0 },
      Ca: { CaSO4: 0, CaCO3: 0 }, CO3: { CaCO3: 0 }
    };

    function step(key, pairs, saltKey) {
      var ok = true, j;
      for (j = 0; j < pairs.length; j++) if (!(rem[pairs[j][0]] > 0)) ok = false;
      if (!ok) return;
      var a = pairs[0], b = pairs[1];
      var byA = (rem[a[0]] / a[1]) * MW[saltKey];
      var byB = (rem[b[0]] / b[1]) * MW[saltKey];
      var s = Math.min(byA, byB);
      rem[a[0]] -= s * (a[1] / MW[saltKey]);
      rem[b[0]] -= s * (b[1] / MW[saltKey]);
      salts[saltKey] = s;
      if (usage[a[0]] && usage[a[0]][saltKey] !== undefined) usage[a[0]][saltKey] = s * (a[1] / MW[saltKey]);
      if (usage[b[0]] && usage[b[0]][saltKey] !== undefined) usage[b[0]][saltKey] = s * (b[1] / MW[saltKey]);
    }

    step('MgSO4', [['Mg', MW.Mg], ['SO4', MW.SO4]], 'MgSO4');
    step('K2SO4', [['K', 2 * MW.K], ['SO4', MW.SO4]], 'K2SO4');
    step('KCl', [['K', MW.K], ['Cl', MW.Cl]], 'KCl');
    step('MgCl2', [['Mg', MW.Mg], ['Cl', 2 * MW.Cl]], 'MgCl2');
    step('NaCl', [['Na', MW.Na], ['Cl', MW.Cl]], 'NaCl');
    step('CaSO4', [['Ca', MW.Ca], ['SO4', MW.SO4]], 'CaSO4');
    step('Na2SO4', [['Na', 2 * MW.Na], ['SO4', MW.SO4]], 'Na2SO4');
    step('CaCO3', [['Ca', MW.Ca], ['CO3', MW.CO3]], 'CaCO3');

    var total = 0, k;
    for (k in salts) total += salts[k];
    return { salts: salts, usage: usage, total: total };
  }

  /* 2. Full batch plan. */
  function compute(inp) {
    inp = inp || {};
    var assay = inp.assay || {};
    var Ca = num(assay.Ca), Mg = num(assay.Mg), SO4 = num(assay.SO4), Cl = num(assay.Cl),
      Na = num(assay.Na), K = num(assay.K), CO3 = num(assay.CO3), Br = num(assay.Br),
      HCO3 = num(assay.HCO3), others = num(assay.others);

    var rxnEff = num(inp.rxnEff, 0.88) > 0 ? num(inp.rxnEff, 0.88) : 0.88;
    var purityKCl = num(inp.purityKCl, 0.975) > 0 ? num(inp.purityKCl, 0.975) : 0.975;
    var convEff = num(inp.convEff, 0.65);
    var sopPurityPct = num(inp.sopPurity, 96);
    var sopPurity = sopPurityPct > 0 ? sopPurityPct / 100 : 0.96;
    var targetTS = num(inp.targetTS, 45) > 0 ? num(inp.targetTS, 45) : 45;
    var sol = num(inp.solubility, 37) > 0 ? num(inp.solubility, 37) : 37;

    var TS = Ca + Mg + SO4 + Cl + Na + K + CO3 + Br + HCO3 + others;
    var moist = Math.max(0, 100 - TS);

    var asm = assembleSalts({ Ca: Ca, Mg: Mg, SO4: SO4, Cl: Cl, Na: Na, K: K, CO3: CO3, Br: Br, HCO3: HCO3 });
    var salts = asm.salts, usage = asm.usage, totalSolid = asm.total;

    var manual = !!inp.manual;
    var rawQty, unitText, batchKg;

    if (!manual) {
      var batchVal = num(inp.batchValue, 15);
      batchKg = batchVal * (inp.batchUnit === 'ton' ? 1000 : 1);
      var sch1 = (salts.K2SO4 + salts.MgSO4) / 100 * 402 / (MW.K2SO4 + MW.MgSO4);
      var kcl1 = sch1 * (149 / 403) / (purityKCl * rxnEff);
      var net1 = Math.max(0, kcl1 - salts.KCl / 100);
      var total1 = 1 + net1 + net1 * 100 / sol;
      rawQty = total1 > 0 ? batchKg / total1 : 0;
      unitText = 'kg';
    } else {
      rawQty = num(inp.rawValue, 90);
      unitText = inp.rawUnit || 'kg';
      batchKg = rawQty;
    }

    var k2so4Qty = rawQty * (salts.K2SO4 / 100);
    var mgso4Qty = rawQty * (salts.MgSO4 / 100);
    var kclAvailQty = rawQty * (salts.KCl / 100);

    var actualSchoenite = (k2so4Qty + mgso4Qty) * (402 / (MW.K2SO4 + MW.MgSO4));
    var totalKCl = actualSchoenite * (149 / 403) / (purityKCl * rxnEff);
    var netKCl = Math.max(0, totalKCl - kclAvailQty);
    var waterKCl = netKCl * (100 / sol);
    var k2so4Formed = actualSchoenite * (348 / 402) * convEff;
    var eqvSOP = k2so4Formed / sopPurity;

    var waterRaw = rawQty * moist / 100;
    var totalWater = waterRaw + waterKCl;
    var charge = rawQty + netKCl + waterKCl;
    var solidsMass = rawQty * (100 - moist) / 100 + netKCl;

    var rawTS = charge > 0 ? 100 * solidsMass / charge : 0;
    var extraWater = rawTS > targetTS ? Math.max(0, solidsMass / (targetTS / 100) - charge) : 0;
    var finalTS = (charge + extraWater) > 0 ? 100 * solidsMass / (charge + extraWater) : 0;
    var finalMoist = 100 - finalTS;
    var totalBatchWeight = charge + extraWater;

    var tsMin = Math.max(0, targetTS - 2), tsMax = targetTS;
    var tsOk = finalTS >= tsMin && finalTS <= tsMax + 0.1;
    var moistMin = 100 - tsMax, moistMax = 100 - tsMin;
    var moistOk = finalMoist >= moistMin - 0.1 && finalMoist <= moistMax + 0.1;

    var order = [
      ['MgSO₄', salts.MgSO4], ['K₂SO₄', salts.K2SO4], ['KCl', salts.KCl],
      ['MgCl₂', salts.MgCl2], ['NaCl', salts.NaCl]
    ];
    if (salts.CaSO4 > 0) order.push(['CaSO₄', salts.CaSO4]);
    if (salts.Na2SO4 > 0) order.push(['Na₂SO₄', salts.Na2SO4]);
    if (salts.CaCO3 > 0) order.push(['CaCO₃', salts.CaCO3]);

    var audit = {
      K: { available: K, inK2SO4: usage.K.K2SO4 || 0, inKCl: usage.K.KCl || 0 },
      Mg: { available: Mg, inMgSO4: usage.Mg.MgSO4 || 0, inMgCl2: usage.Mg.MgCl2 || 0 },
      SO4: { available: SO4, inMgSO4: usage.SO4.MgSO4 || 0, inK2SO4: usage.SO4.K2SO4 || 0 },
      Cl: { available: Cl, inKCl: usage.Cl.KCl || 0, inMgCl2: usage.Cl.MgCl2 || 0 }
    };
    audit.K.diff = audit.K.available - (audit.K.inK2SO4 + audit.K.inKCl);
    audit.Mg.diff = audit.Mg.available - (audit.Mg.inMgSO4 + audit.Mg.inMgCl2);
    audit.SO4.diff = audit.SO4.available - (audit.SO4.inMgSO4 + audit.SO4.inK2SO4 +
      (usage.SO4.CaSO4 || 0) + (usage.SO4.Na2SO4 || 0));
    audit.Cl.diff = audit.Cl.available - (audit.Cl.inKCl + audit.Cl.inMgCl2 + (usage.Cl.NaCl || 0));

    return {
      TS: TS, moist: moist, totalSolid: totalSolid, salts: salts, usage: usage, order: order,
      manual: manual, unitText: unitText, batchKg: batchKg, rawQty: rawQty,
      k2so4Qty: k2so4Qty, mgso4Qty: mgso4Qty, kclAvailQty: kclAvailQty,
      actualSchoenite: actualSchoenite, totalKCl: totalKCl, netKCl: netKCl, waterKCl: waterKCl,
      k2so4Formed: k2so4Formed, eqvSOP: eqvSOP, waterRaw: waterRaw, totalWater: totalWater,
      charge: charge, solidsMass: solidsMass, extraWater: extraWater,
      finalTS: finalTS, finalMoist: finalMoist, totalBatchWeight: totalBatchWeight,
      tsMin: tsMin, tsMax: tsMax, tsOk: tsOk, moistMin: moistMin, moistMax: moistMax, moistOk: moistOk,
      audit: audit, purityKCl: purityKCl, sopPurityPct: sopPurityPct, targetTS: targetTS, rxnEff: rxnEff, convEff: convEff
    };
  }

  return { MW: MW, IONS: IONS, compute: compute, assembleSalts: assembleSalts };
});
