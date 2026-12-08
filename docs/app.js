'use strict';

const $ = id => document.getElementById(id);
const marks = ['#1c7773', '#ae503c', '#406299', '#99570c', '#6b5293'];
const display = new Intl.NumberFormat('en', {maximumFractionDigits: 2});
const percent = x => `${display.format(x)}%`;
const steps = ['Pre-oxidation', 'Coagulation', 'Biological filtration', 'Optional barriers', 'Terminal disinfection'];

function node(tag, text, cls) {
  const item = document.createElement(tag);
  if (text !== undefined) item.textContent = text;
  if (cls) item.className = cls;
  return item;
}

function select(id, entries) {
  $(id).replaceChildren(...entries.map(([value, label]) => new Option(label, value)));
}

function table(id, rows) {
  $(id).tBodies[0].replaceChildren(...rows.map(row => {
    const tr = node('tr');
    for (const [text, cls] of row) tr.append(node('td', text, cls));
    return tr;
  }));
}

function notice(parent, text) {
  parent.replaceChildren(node('p', text, 'hint'));
}

function rule(parent, title, description, detail, tag) {
  const div = node('div', undefined, 'rule');
  div.append(node('strong', title));
  if (tag) div.append(node('span', tag, tag === 'Candidate' ? 'tag' : 'tag evidence'));
  if (description) div.append(node('p', description));
  if (detail) div.append(node('p', detail));
  parent.append(div);
}

function axes(canvas, limits, xLabel, yLabel, tickLabels) {
  const c = canvas.getContext('2d');
  const p = {x: 68, y: 22, w: canvas.width - 90, h: canvas.height - 78};
  const [xmin, xmax, ymin, ymax] = limits;
  const sx = x => p.x + (x - xmin) * p.w / (xmax - xmin);
  const sy = y => p.y + (ymax - y) * p.h / (ymax - ymin);
  c.clearRect(0, 0, canvas.width, canvas.height);
  c.font = '14px Segoe UI, Arial, sans-serif';
  c.fillStyle = '#476167';
  for (let i = 0; i <= 4; i += 1) {
    const value = ymin + (ymax - ymin) * i / 4;
    const y = sy(value);
    c.beginPath(); c.strokeStyle = '#d7e3e0';
    c.moveTo(p.x, y); c.lineTo(p.x + p.w, y); c.stroke();
    c.textAlign = 'right'; c.textBaseline = 'middle';
    c.fillText(display.format(value), p.x - 8, y);
  }
  for (const [i, label] of tickLabels) {
    c.textAlign = 'center'; c.textBaseline = 'top';
    c.fillText(label, sx(i), p.y + p.h + 8);
  }
  c.textAlign = 'center'; c.textBaseline = 'middle';
  c.fillText(xLabel, p.x + p.w / 2, canvas.height - 14);
  c.save(); c.translate(14, p.y + p.h / 2); c.rotate(-Math.PI / 2); c.fillText(yLabel, 0, 0); c.restore();
  return {c, sx, sy, p};
}

function plotSeries(canvas, rows, xLabel, yLabel) {
  const unique = [...new Set(rows.map(r => r.x))].sort((a,b) => a-b);
  const range = Math.max(unique.at(-1) - unique[0], 0.01);
  const bounds = rows.flatMap(r => [r.y - (r.lo || 0),r.y + (r.hi || 0)]);
  const low = Math.min(0, ...bounds);
  const high = Math.max(1, ...bounds);
  const {c, sx, sy} = axes(canvas, [unique[0] - range * .06, unique.at(-1) + range * .06, low, high * 1.06],
    xLabel, yLabel, unique.filter((v,i) => unique.length <= 8 || i % Math.ceil(unique.length / 7) === 0 || i === unique.length - 1).map(v => [v, display.format(v)]));
  const names = [...new Set(rows.map(r => r.series))];
  names.forEach((name,i) => {
    const points = rows.filter(r => r.series === name).sort((a,b) => a.x - b.x);
    c.strokeStyle = c.fillStyle = marks[i % marks.length];
    c.lineWidth = 2;
    c.beginPath();
    points.forEach((r,j) => (j === 0 ? c.moveTo(sx(r.x),sy(r.y)) : c.lineTo(sx(r.x),sy(r.y))));
    c.stroke();
    for (const r of points) {
      const x=sx(r.x), y=sy(r.y);
      if (r.lo || r.hi) errorBar(c,x,sy(r.y + (r.hi || 0)),sy(r.y - (r.lo || 0)));
      c.beginPath(); c.arc(x,y,3.5,0,Math.PI*2); c.fill();
    }
  });
  return names;
}

function errorBar(c, x, top, bottom) {
  c.beginPath(); c.moveTo(x,top); c.lineTo(x,bottom);
  c.moveTo(x-4,top); c.lineTo(x+4,top); c.moveTo(x-4,bottom); c.lineTo(x+4,bottom); c.stroke();
}

function fieldPlot(rows) {
  const baseline = rows.find(r => r.scenario === 'S1');
  const metrics = [['b', marks[0]], ['t', marks[1]]];
  const top = Math.ceil(Math.max(100, ...rows.flatMap(r => metrics.map(([k]) => 100 * r[`${k}_max`] / baseline[`${k}_mean`]))) / 50) * 50;
  const {c, sx, sy, p} = axes($('field-chart'), [-.47, rows.length - .53, 0, top], 'Operating regime', 'Relative burden (% of S1)', rows.map((r,i) => [i,r.scenario]));
  c.strokeStyle = '#a6b8b3'; c.setLineDash([4,4]); c.beginPath(); c.moveTo(p.x,sy(100)); c.lineTo(p.x+p.w,sy(100)); c.stroke(); c.setLineDash([]);
  rows.forEach((r,i) => metrics.forEach(([kind,color],j) => {
    const x=sx(i) + (j === 0 ? -22 : 22), y=sy(r[`${kind}_rel_pct`]);
    c.fillStyle=color; c.fillRect(x-18,y,36,sy(0)-y);
    c.strokeStyle='#253b3d'; c.lineWidth=1.25;
    errorBar(c,x,sy(100*r[`${kind}_max`]/baseline[`${kind}_mean`]),sy(100*r[`${kind}_min`]/baseline[`${kind}_mean`]));
  }));
}

function resultsCanvas(canvas) {
  const {width, height} = canvas.getBoundingClientRect();
  const scale = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.round(width * scale);
  canvas.height = Math.round(height * scale);
  const c = canvas.getContext('2d');
  c.scale(scale, scale);
  c.font = '12px Segoe UI, Arial, sans-serif';
  c.textBaseline = 'middle';
  return {c, width, height};
}

function plotFormation(canvas, records, selected) {
  const {c, width, height} = resultsCanvas(canvas);
  const left = 58, right = width - 13, top = 10, bottom = height - 34;
  const row = (bottom - top) / records.length;
  const x = value => left + (value + 1.25) / 2.25 * (right - left);
  const i = records.findIndex(r => r.endpoint === selected);
  c.fillStyle = '#e1f2ec';
  c.fillRect(0, top + i * row, right, row);
  for (const tick of [-1, -.5, 0, .5, 1]) {
    c.strokeStyle = tick === 0 ? '#718c88' : '#d7e3e0';
    c.beginPath(); c.moveTo(x(tick), top); c.lineTo(x(tick), bottom); c.stroke();
    c.fillStyle = '#476167'; c.textAlign = 'center';
    c.fillText(display.format(tick).replace('-', '−'), x(tick), bottom + 10);
  }
  c.fillText('Median R²', (left + right) / 2, bottom + 26);
  const colors = [marks[0], marks[2]];
  records.forEach((r, j) => {
    const y = top + (j + .5) * row;
    c.fillStyle = '#112e32'; c.textAlign = 'left';
    c.font = (j === i ? '700 ' : '') + '12px Segoe UI, Arial, sans-serif';
    c.fillText(r.endpoint, 5, y);
    r.r2.forEach((value, k) => {
      c.fillStyle = colors[k];
      c.fillRect(Math.min(x(0), x(value)), y + (k ? 1 : -7), Math.max(1, Math.abs(x(value) - x(0))), 6);
    });
  });
}

function plotHalophenols(canvas, data, ratios) {
  const {c, width, height} = resultsCanvas(canvas);
  const labels = ratios
    ? [['4-Br','/ Ph + Br'],['4-Br','/ 4-Cl + Br'],['4-Br','/ 2-Br'],['4-Br + Br','/ 4-Br']]
    : [['Ph'],['Ph','+ Br'],['4-Cl'],['4-Cl','+ Br'],['4-Br'],['4-Br','+ Br'],['2-Br']];
  const plotLeft = 48, plotRight = width - 14;
  const step = (plotRight - plotLeft) / labels.length;
  const x = i => plotLeft + (i + .5) * step;
  const limit = (xs, interval) => Math.ceil(Math.max(...xs.map(([v, sd]) => v + sd)) / interval) * interval;

  function panel(series, low, high, title, max, reference) {
    const y = v => high - (v / max) * (high - low);
    c.fillStyle = '#476167'; c.textAlign = 'left';
    c.fillText(title, plotLeft, low - 12);
    for (const value of [0, max / 2, max]) {
      c.strokeStyle = '#d7e3e0';
      c.beginPath(); c.moveTo(plotLeft, y(value)); c.lineTo(plotRight, y(value)); c.stroke();
      c.fillStyle = '#476167'; c.textAlign = 'right';
      c.fillText(display.format(value), plotLeft - 8, y(value));
    }
    if (reference) {
      c.setLineDash([4, 4]); c.strokeStyle = '#718c88';
      c.beginPath(); c.moveTo(plotLeft, y(1)); c.lineTo(plotRight, y(1)); c.stroke();
      c.setLineDash([]);
    }
    const w = Math.min(23, step * (series.length === 2 ? .29 : .6));
    series.forEach(([values, color], j) => values.forEach(([value, sd], i) => {
      const center = x(i) + (j - (series.length - 1) / 2) * (w + 3);
      c.fillStyle = color; c.fillRect(center - w / 2, y(value), w, high - y(value));
      c.strokeStyle = '#233e41'; c.lineWidth = 1.2;
      errorBar(c, center, y(value + sd), y(Math.max(0, value - sd)));
    }));
  }

  const b = ratios ? data.map(r => r.b) : data.map(r => [r.b,r.b_sd]);
  const t = ratios ? data.map(r => r.t) : data.map(r => [r.t * 1e4,r.t_sd * 1e4]);
  if (ratios) {
    panel([[b,marks[0]],[t,marks[1]]],28,height - 44,'Paired ratio',limit([...b,...t],1),true);
  } else {
    const middle = (height - 44 + 28) / 2;
    panel([[b,marks[0]]],28,middle - 16,'B₃ (µmol L⁻¹)',limit(b,.25));
    panel([[t,marks[1]]],middle + 18,height - 44,'T₃ (×10⁴)',limit(t,.5));
  }
  c.fillStyle = '#476167'; c.textAlign = 'center';
  c.font = (width < 420 ? '10' : '12') + 'px Segoe UI, Arial, sans-serif';
  labels.forEach((parts, i) => parts.forEach((s, line) => c.fillText(s,x(i),height - 32 + 14 * line)));
}

function evidenceCards(data) {
  const {formation, experiment, comparisons, mechanism, robustness, allocation} = data;
  const digits = (value, places = 2) => value.toFixed(places).replace(/^-/, '−');
  const pm = (value, sd, places) => `${digits(value, places)} ± ${digits(sd, places)}`;
  select('endpoint', formation.map(row => [row.endpoint, row.endpoint]));
  $('endpoint').value = 'TCM';
  const formationChart = $('formation-chart');
  const mechanismChart = $('mechanism-chart');
  const showRatios = () => $('mechanism-view').value === 'ratios';
  const redrawFormation = () => plotFormation(formationChart, formation, $('endpoint').value);
  const redrawMechanism = () => plotHalophenols(mechanismChart, showRatios() ? comparisons : experiment, showRatios());

  function formationView() {
    const r = formation.find(row => row.endpoint === $('endpoint').value);
    table('formation-metrics', ['Condition held out', 'Precursor held out'].map((label, i) =>
      [[label], [r.routes[i]], [digits(r.r2[i], 3), 'num']]));
    $('shap-track').firstElementChild.style.width = `${r.shap[0]}%`;
    $('shap-values').replaceChildren(...['Molecular structure', 'Water & reaction context'].map((label, i) => {
      const entry = node('span');
      entry.append(node('i', undefined, i ? 'context-key' : 'b-key'), document.createTextNode(`${label} ${digits(r.shap[i])}%`));
      return entry;
    }));
    $('formation-features').replaceChildren(...r.features.map(([label, share]) => {
      const line = node('div', undefined, 'feature-item');
      const track = node('span', undefined, 'share-track');
      const segment = node('span');
      segment.style.width = `${share / r.features[0][1] * 100}%`;
      track.setAttribute('aria-hidden', 'true'); track.append(segment);
      line.append(node('span', label), track, node('strong', `${digits(share)}%`));
      return line;
    }));
    const delta = r.ablation.map(v => (v >= 0 ? '+' : '') + digits(v, 3));
    $('structural-ablation').textContent = `${r.endpoint}: paired ΔR² ${delta[0]} (TW), ${delta[1]} (ET). Across 20 endpoints, ${robustness.gains[0]} improve on TW and ${robustness.gains[1]} on ET (Table S8).`;
    redrawFormation();
  }

  const [intrinsic, context] = robustness.shap;
  $('shap-mean').textContent = `20-endpoint reference: ${digits(intrinsic)}% structure and ${digits(context)}% water & reaction context. Each endpoint has equal weight.`;
  const permutation = robustness.permutation;
  $('potency-permutation').textContent = `${permutation.n} assignments of five potency weights at fixed concentrations (${permutation.conditions} conditions). Observed B₅–T₅ Pearson r = ${digits(permutation.actual)}, with alternatives ${digits(permutation.alternatives[0])}–${digits(permutation.alternatives[1])} (Table S16).`;

  const [, chlorinated, brominated] = mechanism.dft;
  $('bond-enthalpy').textContent = `Para C–Br ${digits(brominated.enthalpy)} vs C–Cl ${digits(chlorinated.enthalpy)} kJ mol⁻¹. These DFT values describe bond homolysis (Text S7, Table S20).`;
  table('dft-table', mechanism.dft.map(r => [[r.label], [digits(r.electron_ev), 'num'],
    [r.enthalpy === null ? '—' : `${r.bond} ${digits(r.enthalpy)}`, 'num'], [r.fukui === null ? '—' : digits(r.fukui), 'num']]));
  $('parent-kinetics').replaceChildren(...mechanism.kinetics.map(([value,sd],i) => {
    const card = node('p', i === 0 ? '2-Bromophenol (ortho)' : '4-Bromophenol (para)');
    card.append(node('strong', `${pm(value * 100,sd * 100)}%`));
    return card;
  }));
  const [lo,hi] = mechanism.dpd_range;
  const [unspiked,spiked] = mechanism.ic_br;
  $('mass-balance').textContent = `Residual oxidant spanned ${digits(lo)}–${digits(hi)} µM as Cl₂. For 4-bromophenol, recoverable bromide averaged ${digits(unspiked)} µM without and ${digits(spiked)} µM with the bromide spike.`;
  const spike = comparisons.at(-1);
  $('bromide-contrast').textContent = `Adding bromide to 4-bromophenol gave B₃ ${pm(...spike.b)} and T₃ ${pm(...spike.t)} relative to unspiked 4-bromophenol.`;

  function mechanismView() {
    const ratios = showRatios();
    $('mechanism-label').textContent = ratios ? 'Paired contrast' : 'Condition';
    $('mechanism-b').textContent = ratios ? 'B₃ ratio' : 'B₃ (µmol L⁻¹)';
    $('mechanism-t').textContent = ratios ? 'T₃ ratio' : 'T₃ (×10⁴)';
    const rows = ratios ? comparisons.map(r => [[r.label], [pm(...r.b), 'num'], [pm(...r.t), 'num']])
      : experiment.map(r => [[r.label], [pm(r.b, r.b_sd, 4), 'num'], [pm(r.t * 1e4, r.t_sd * 1e4, 4), 'num']]);
    table('mechanism-table', rows);
    redrawMechanism();
  }

  function allocationView() {
    const selected = $('allocation-view').value;
    const outcome = $('allocation-metric').value;
    const visible = allocation.filter(r => selected === 'all' || (selected === 'regulatory') === ['us', 'eu', 'gb'].includes(r.id));
    const metrics = outcome === 'both' ? ['b', 't'] : [outcome];
    $('allocation-bars').replaceChildren(...visible.map(r => {
      const row = node('div', undefined, 'allocation-row');
      row.append(node('strong', r.label));
      for (const key of metrics) {
        const line = node('div', undefined, 'allocation-line');
        const value = r[key];
        const track = node('span', undefined, 'allocation-track');
        const bar = node('span', undefined, key === 'b' ? 'burden-bar' : 'toxicity-bar');
        bar.style.left = `${50 + Math.min(0, value) * 50 / 30}%`;
        bar.style.width = `${Math.abs(value) * 50 / 30}%`;
        track.setAttribute('aria-hidden', 'true');
        track.append(bar);
        const name = key === 'b' ? 'B₁₉' : 'T₁₈';
        line.append(node('span', name), track, node('span', `${value > 0 ? '+' : ''}${digits(value)}%`, 'allocation-value'));
        row.append(line);
      }
      return row;
    }));
  }

  $('endpoint').addEventListener('change', formationView);
  formationChart.addEventListener('click', event => {
    const bounds = formationChart.getBoundingClientRect();
    const row = Math.floor((event.clientY - bounds.top - 10) * formation.length / (bounds.height - 44));
    if (row < 0 || row >= formation.length) return;
    $('endpoint').value = formation[row].endpoint;
    formationView();
  });
  $('mechanism-view').addEventListener('change', mechanismView);
  $('allocation-view').addEventListener('change', allocationView);
  $('allocation-metric').addEventListener('change', allocationView);
  formationView();
  mechanismView();
  allocationView();
  const resize = new ResizeObserver(() => { redrawFormation(); redrawMechanism(); });
  resize.observe(formationChart);
  resize.observe(mechanismChart);
}

function chemistryFrame(canvas, yLimits, yTicks, ylabel) {
  const {c, width, height} = resultsCanvas(canvas);
  const left = 44, right = width - 14, top = 28, bottom = height - 44;
  const y = value => bottom - (value - yLimits[0]) / (yLimits[1] - yLimits[0]) * (bottom - top);
  c.font = (width < 420 ? '11' : '12') + 'px Segoe UI, Arial, sans-serif';
  c.fillStyle = '#476167';
  c.fillText(ylabel,left,12);
  for (const v of yTicks) {
    c.textAlign = 'right';
    c.fillText(display.format(v).replace('-', '−'),left - 7,y(v));
    c.strokeStyle = v === 0 ? '#718c88' : '#d7e3e0';
    c.beginPath(); c.moveTo(left,y(v)); c.lineTo(right,y(v)); c.stroke();
  }
  return {c, left, right, top, bottom, y};
}

function plotChemistryDependence(canvas, data, xLabel, xTicks, yTicks) {
  const xs=data.points.map(([x])=>x);
  const ys=data.points.map(([,y])=>y);
  const bounds=[Math.min(xTicks[0],...xs),Math.max(xTicks.at(-1),...xs)];
  const pad=(bounds[1]-bounds[0])*.045;
  const low=bounds[0]-pad, high=bounds[1]+pad;
  const yl=[Math.min(yTicks[0],...ys),Math.max(yTicks.at(-1),...ys)];
  const yPad=(yl[1]-yl[0])*.035;
  const {c,left,right,bottom,y}=chemistryFrame(canvas,[yl[0]-yPad,yl[1]+yPad],yTicks,'Mean signed SHAP');
  const x=value=>left+(value-low)/(high-low)*(right-left);
  c.textAlign='center';
  c.fillStyle='#476167';
  xTicks.forEach(value=>c.fillText(display.format(value),x(value),bottom+12));
  c.fillText(xLabel,(left+right)/2,bottom+29);
  c.fillStyle='rgba(28,119,115,.53)';
  for (const [vx,vy] of data.points) {
    c.beginPath(); c.arc(x(vx),y(vy),2.8,0,Math.PI*2); c.fill();
  }
  c.strokeStyle=marks[0];
  c.lineWidth=2.3;
  c.beginPath();
  data.trend.forEach(([vx,vy],i)=>i===0 ? c.moveTo(x(vx),y(vy)) : c.lineTo(x(vx),y(vy)));
  c.stroke();
}

function plotChemistryGroups(canvas, groups, colors, yTicks, yLabel, percentages) {
  const {c,left,right,bottom,y}=chemistryFrame(canvas,[0,yTicks.at(-1)],yTicks,yLabel);
  const groupWidth=(right-left)/groups.length;
  const columnWidth=Math.min(38,groupWidth/(colors.length+1.35));
  c.textAlign='center';
  groups.forEach(([label,...amounts],i)=>{
    const center=left+(i+.5)*groupWidth;
    c.fillStyle='#476167';
    c.fillText(label,center,bottom+17);
    amounts.forEach((v,j)=>{
      const x=center+(j-(amounts.length-1)/2)*(columnWidth+5);
      c.fillStyle=colors[j];
      c.fillRect(x-columnWidth/2,y(v),columnWidth,bottom-y(v));
      c.fillStyle='#112e32';
      c.fillText(percentages?v.toFixed(2):String(v),x,y(v)-10);
    });
  });
}

function chemistryExplorer(data) {
  const {saturation,nitrogen,oxygen,stability,bromine}=data;
  const signed=v=>v.toFixed(2).replace('-', '−');
  const rho=v=>`ρ = ${signed(v)}`;
  const percent2=v=>`${v.toFixed(2)}%`;
  const scientific=([v,exp])=>`${v.toFixed(2)} × 10${String(exp).replace(/[0-9]/g,n=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(n)])} M⁻¹ h⁻¹`;
  const chart=$('chemistry-chart');
  const theme=$('chemistry-theme');
  const bars=$('chemistry-bars');
  const green='b-key', red='t-key', neutral='neutral-key';
  const dependence=(d,xLabel,x,y)=>()=>plotChemistryDependence(chart,d,xLabel,x,y);
  const saturated=([n,m])=>`Displays ${n} precursor means from ${display.format(m)} records and the published LOWESS curve. Signed SHAP values use the log-molar-yield scale.`;
  const themes={
    saturation:{
      chart:'TCM · sp³ carbon fraction',
      draw:dependence(saturation.dependence,'Fraction of sp³-hybridized carbon',[0,.25,.5,.75,1],[-.5,-.25,0,.25,.5]),
      metrics:[['Row-weighted',rho(saturation.rho[0])],['Precursor-weighted',rho(saturation.rho[1])]],
      summary:saturated(saturation.dependence.counts),
      title:'Carbon-skeleton saturation',
      reading:'As the fraction of sp³ carbon increases, the contribution to predicted TCM yield tends to fall. This agrees with the higher chlorine reactivity of activated aromatic rings compared with aliphatic carbon chains.',
      detail:'The negative direction persists when whole precursors are held out. The dependence summarizes model attribution across precursor structures.',
      source:'Fig. 3b and Supplementary Table S18.'
    },
    nitrogen:{
      chart:'TCAN · nitrogen mass fraction',
      draw:dependence(nitrogen.dependence,'Nitrogen mass fraction (%)',[0,10,20,30],[-.6,-.3,0,.3,.6]),
      bars:['TCNM · nitro descriptor share',['Condition-held (TW)','Precursor-held (ET)'],nitrogen.nitro,50],
      metrics:[['TCAN · condition-held',rho(nitrogen.rho[0])],['TCAN · precursor-held',rho(nitrogen.rho[1])]],
      summary:saturated(nitrogen.dependence.counts),
      title:'Nitrogen content and functional state',
      reading:'TCAN attribution rises with precursor nitrogen mass fraction, while amines and amides can differ at similar nitrogen content. The configuration of nitrogen helps explain why a single nitrogen fraction gives an incomplete picture.',
      detail:'For TCNM, the nitro descriptor has a larger attribution share in the precursor-transfer model. N-chlorination and C–N cleavage provide chemical context in amine and nitro-aromatic systems.',
      source:'Fig. 3a,c and Supplementary Tables S17–S18.'
    },
    oxygen:{
      chart:'TCAL · polarizability',
      draw:dependence(oxygen.dependence,'Molecular polarizability (Å³)',[0,15,30,45],[-.25,0,.25]),
      bars:['DCAA · leading descriptor shares',['pKₐ','Polarizability','Maximum positive partial charge'],oxygen.dcaa,12],
      metrics:[['TCAL · condition-held',rho(oxygen.rho[0])],['TCAL · precursor-held',rho(oxygen.rho[1])]],
      summary:saturated(oxygen.dependence.counts),
      title:'Polarity, ionization and ring cleavage',
      reading:'TCAL attribution decreases with polarizability under both holdout schemes. The manuscript also reports positive attribution for polar surface area, so the two descriptors convey different features of the same precursor.',
      detail:'For DCAA, pKₐ, polarizability and maximum positive partial charge are leading descriptors. Their contributions are consistent with substituent and ionization effects on ring cleavage.',
      source:'Fig. 3d and Supplementary Tables S17–S18.'
    },
    stability:{
      chart:'Directions in matched concentration–time series',
      draw:()=>plotChemistryGroups(chart,stability.counts.map(([ep,,up,down,zero,flat])=>[ep,up,down,zero+flat]),[marks[0],marks[1],'#748c88'],[0,10,20,30,40],'Number of series',false),
      legend:[['Rising',green],['Declining',red],['Zero rank / constant',neutral]],
      metrics:[['TCAN alkaline hydrolysis',scientific(stability.hydrolysis[0])],['DCAN alkaline hydrolysis',scientific(stability.hydrolysis[1])]],
      summary:'The neutral bar includes one nonconstant DCAN series with zero rank correlation and three constant TCAN series with undefined rank correlation.',
      title:'Formation and persistence',
      reading:`DCAN rose in ${stability.counts[0][2]} of ${stability.counts[0][1]} matched time series, whereas TCAN declined or was constant in ${stability.counts[1][3]+stability.counts[1][5]} of ${stability.counts[1][1]}. Endpoint concentration reflects both production and loss.`,
      detail:`Published alkaline hydrolysis rates at ${stability.temperature_c} °C differ by about twenty-fold. The measured series compare net accumulation across matched conditions.`,
      source:'Figs. S124, S135 and Supplementary Tables S18–S19.'
    },
    bromine:{
      chart:'Brominated THMs · condition-held SHAP share',
      draw:()=>plotChemistryGroups(chart,bromine.attribution,[marks[0],marks[1]],[0,10,20,30],'SHAP share (%)',true),
      legend:[['Aryl-Br',green],['Inorganic Br⁻',red]],
      metrics:bromine.attribution.map(([ep,a,b])=>[ep,`${percent2(a)} / ${percent2(b)}`]),
      summary:'Shown as percentages of mean absolute SHAP within each endpoint, on the condition route.',
      title:'Bound and aqueous bromine',
      reading:'Aryl-Br has a larger attribution share than inorganic bromide for DCBM and DBCM. The two shares are similar for TBM.',
      detail:'The model shares motivate the DFT and seven chlorination conditions below. Those comparisons address bond lability, ring position and aqueous bromide competition separately.',
      source:'Supplementary Tables S17–S18 and Fig. 3e–g.'
    }
  };

  function update() {
    const view=themes[theme.value];
    $('chemistry-chart-title').textContent=view.chart;
    $('chemistry-reading-title').textContent=view.title;
    $('chemistry-reading').textContent=view.reading;
    $('chemistry-summary').textContent=view.summary;
    $('chemistry-detail').textContent=view.detail;
    $('chemistry-source').textContent=view.source;
    $('chemistry-values').replaceChildren(...view.metrics.map(([k,v])=>{
      const item=node('div');
      item.append(node('dt',k),node('dd',v));
      return item;
    }));
    $('chemistry-legend').replaceChildren(...(view.legend||[]).map(([title,cls])=>{
      const row=node('span');
      row.append(node('i',undefined,cls),document.createTextNode(title));
      return row;
    }));
    bars.hidden=!view.bars;
    bars.closest('.chemistry-grid').classList.toggle('has-secondary',Boolean(view.bars));
    bars.replaceChildren();
    if (view.bars) {
      const [title,labels,amounts,maximum]=view.bars;
      bars.append(node('h4',title));
      labels.forEach((label,i)=>{
        const row=node('div',undefined,'feature-item');
        const track=node('div',undefined,'share-track');
        const fill=node('span');
        fill.style.width=`${100*amounts[i]/maximum}%`;
        if (theme.value==='nitrogen' && i===1) fill.style.background=marks[1];
        track.setAttribute('aria-hidden','true');
        track.append(fill);
        row.append(node('span',label),track,node('strong',percent2(amounts[i])));
        bars.append(row);
      });
    }
    view.draw();
  }
  theme.addEventListener('change',update);
  update();
  new ResizeObserver(()=>themes[theme.value].draw()).observe(chart);
}

function init(data) {
  const {archetypes,families,portfolio,steps:ruleSteps,scenarios,candidates,contact,protection,validation} = data;
  const familyLabel = new Map(families.map(r => [r.id,r.label]));
  select('archetype', archetypes.map(r => [r.id,r.label]));
  select('scenario', scenarios.map(r => [r.id,r.label]));
  select('step', steps.map((name,i) => [String(i+1),`${i+1}. ${name}`]));
  $('facilities').replaceChildren(...families.map(r => {
    const label=node('label');
    const input=node('input'); input.type='checkbox'; input.value=r.id; input.checked=true;
    label.append(input,document.createTextNode(r.label));
    return label;
  }));

  function portfolioView() {
    const available = new Set([...$('facilities').querySelectorAll('input:checked')].map(n => n.value));
    const a=$('archetype').value, scenario=$('scenario').value, metric=$('metric').value;
    const target = Math.min(100,Math.max(0,Number($('target').value) || 0));
    const pane=$('barriers'); pane.replaceChildren();
    const filtered=portfolio.filter(r => r.archetype === a && available.has(r.family));
    for (const r of filtered) rule(pane, familyLabel.get(r.family) || r.family, r.rationale, r.guardrail, r.priority === 'candidate' ? 'Candidate' : 'Check evidence');
    if (!filtered.length) notice(pane,'Choose at least one facility to inspect its evidence.');
    const values = candidates.filter(r => r.scenario_id === scenario && r.variant === $('variant').value && (r.family === 'NONE' || available.has(r.family === 'O3' || r.family === 'AOP' ? 'O3AOP' : r.family)));
    table('candidates', values.map(r => [[r.label || r.action_id], [percent(r[metric]*100),'num'],
      r[metric]*100 <= target+1e-9 ? ['Meets target','qual'] : ['Above target','noqual']]));
  }

  function stepView() {
    const p=$('step-detail');p.replaceChildren();
    const shown=ruleSteps.filter(r => Number.parseInt(r.step,10) === Number($('step').value));
    shown.forEach(r => rule(p, familyLabel.get(r.family) || r.family || 'Evidence',r.window,r.guardrail || r.rationale));
    if (!shown.length) notice(p,'No operating window is tabulated for this selection.');
  }

  function evidenceView(reset) {
    const isContact=$('view').value === 'contact';
    const records=isContact ? contact : protection;
    if (reset) {
      const groups=[...new Set(records.map(r => r.group))];
      select('series',groups.map(g => [g,g]));
    }
    const selected=records.filter(r => r.group === $('series').value);
    $('chart-title').textContent=isContact ? 'Removal versus bed contact time' : 'Carbon removal versus toxicity target';
    if (!selected.length) { $('evidence-summary').textContent='No saved series for this selection.'; return; }
    const names=plotSeries($('evidence-chart'),selected,isContact ? 'Empty-bed contact time (min)' : 'Target fraction (α)',isContact ? 'Removal (%)' : 'Carbon removed (mg C/L)');
    $('evidence-summary').replaceChildren(...names.map((name,i) => {
      const marker=node('span',`${i ? '  ·  ' : ''}${name}`);marker.style.color=marks[i%marks.length];return marker;
    }));
  }

  function measuredView() {
    const rows=validation.filter(r => r.lod_policy === $('lod').value);
    table('regimes',rows.map(r => [[`${r.scenario} · ${r.operation}`],[percent(r.b_rel_pct),'num'],[percent(r.t_rel_pct),'num'],[String(r.n),'num']]));
    fieldPlot(rows);
  }

  for (const id of ['archetype','scenario','variant','metric','target','facilities']) $(id).addEventListener('change',portfolioView);
  $('step').addEventListener('change',stepView);
  $('view').addEventListener('change',() => evidenceView(true));
  $('series').addEventListener('change',() => evidenceView(false));
  $('lod').addEventListener('change',measuredView);
  portfolioView(); stepView(); evidenceView(true); measuredView();
  $('status').textContent='';
}

async function readSaved(path) {
  const res = await fetch(path);
  if (!res.ok) throw new Error(`${path} returned HTTP ${res.status}`);
  return res.json();
}

Promise.all([readSaved('./demo.json'), readSaved('./results.json'), readSaved('./chemistry.json')])
  .then(([demo, results, chemistry]) => { evidenceCards(results); chemistryExplorer(chemistry); init(demo); })
  .catch(err => { $('status').textContent=`Could not load the saved evidence: ${err.message}`; });
