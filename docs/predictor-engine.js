// The packed arrays store XGBoost's numerical splits, leaf weights and missing-value routes.
const COLUMN_TYPES = {
  roots: [Uint16Array, 2, 'getUint16'],
  left: [Uint16Array, 2, 'getUint16'],
  right: [Uint16Array, 2, 'getUint16'],
  split: [Uint8Array, 1, 'getUint8'],
  threshold: [Float32Array, 4, 'getFloat32']
};

function unpack(encoded, [Type, bytes, reader]) {
  const raw = Uint8Array.from(atob(encoded), character => character.charCodeAt(0));
  if (raw.length % bytes) throw new Error('Invalid frozen tree array');
  const view = new DataView(raw.buffer);
  return Type.from({length: raw.length / bytes}, (_, i) => view[reader](i * bytes, true));
}

export function preparePredictor(trees, catalogue) {
  if (trees.encoding !== 'xb-numerical-f32-le-v1') throw new Error('Unknown frozen tree format');
  const models = trees.models.map(model => {
    const arrays = Object.fromEntries(Object.entries(COLUMN_TYPES).map(
      ([name, spec]) => [name, unpack(model[name], spec)]
    ));
    return {...model, ...arrays};
  });
  const position = Object.fromEntries(trees.features.map((name, index) => [name, index]));
  return {...trees, models, position, graphPosition: catalogue.graph_features.map(name => position[name])};
}

function predict(model, vector) {
  let margin = Math.fround(Math.log(Math.fround(model.base_score)));
  for (const root of model.roots) {
    let node = root;
    while (model.left[node] !== 65535) {
      const split = model.split[node];
      const value = vector[split & 127];
      const left = Number.isNaN(value) ? Boolean(split & 128) : value < model.threshold[node];
      node = left ? model.left[node] : model.right[node];
    }
    margin = Math.fround(margin + model.threshold[node]);
  }
  const response = Math.fround(Math.exp(margin));
  return Math.fround(Math.fround(response * Math.fround(model.target_scale)) + Math.fround(model.target_shift));
}

function marginalDomain(model, names, values) {
  const outside = [];
  const missing = [];
  const unavailable = [];
  names.forEach((name, index) => {
    const value = values[index];
    const bounds = model.bounds[index];
    if (Number.isNaN(value)) missing.push(name);
    else if (bounds === null) unavailable.push(name);
    else if (value < bounds[0] - 1e-8 || value > bounds[1] + 1e-8) outside.push(name);
  });
  return {
    marginal_domain: outside.length ? 'outside_marginal_range' :
      (missing.length || unavailable.length ? 'incompletely_assessed' : 'within_marginal_ranges'),
    outside_features: outside.sort(), missing_features: missing.sort(), unavailable_bounds: unavailable.sort()
  };
}

export function scoreCatalog(precursor, conditions, disinfectant, assets) {
  if (!Object.hasOwn(assets.disinfectants, disinfectant)) throw new Error('Unknown disinfectant');
  const values = Array(assets.features.length).fill(NaN);
  precursor.features.forEach((value, index) => { values[assets.graphPosition[index]] = value ?? NaN; });
  for (const [key, field] of Object.entries(assets.conditions)) {
    values[assets.position[field]] = conditions[key] ?? NaN;
  }
  for (const [key, column] of Object.entries(assets.disinfectants)) {
    values[assets.position[column]] = Number(key === disinfectant);
  }
  const vector = Float32Array.from(values);
  const precursorMol = conditions.precursor_mg_l / values[assets.position.molar_mass] * 1e-3;
  const hasConcentration = Number.isFinite(precursorMol) && precursorMol > 0;
  const predictions = assets.models.map((model, index) => {
    const known = Boolean(precursor.known_mask & (1 << index));
    const raw = known ? predict(model, vector) : null;
    const yieldValue = known ? Math.max(raw, 0) : null;
    const molar = known && hasConcentration ? yieldValue * precursorMol : null;
    return {
      endpoint: model.endpoint, name: model.name, branch: known ? 'Tweedie' : 'Extra Trees',
      known_precursor_for_endpoint: known, raw_mol_per_mol: raw, yield_mol_per_mol: yieldValue,
      concentration_ug_l: molar === null ? null : molar * model.molar_mass * 1e6,
      concentration_mol_l: molar,
      toxicity: molar === null || model.lc50 === null ? null : molar / model.lc50,
      ...marginalDomain(model, assets.features, values)
    };
  });
  const burden = predictions.filter(row => row.endpoint !== 'TIM' && row.concentration_mol_l !== null);
  const toxic = burden.filter(row => row.toxicity !== null);
  function maxEndpoint(rows, field) {
    return rows.reduce((best, row) => best === null || row[field] > best[field] ? row : best, null)?.endpoint ?? null;
  }
  return {
    predictions, known_count: predictions.filter(row => row.known_precursor_for_endpoint).length,
    burden_umol_l: burden.length ? burden.reduce((sum, row) => sum + row.concentration_mol_l, 0) * 1e6 : null,
    toxicity_index: toxic.length ? toxic.reduce((sum, row) => sum + row.toxicity, 0) : null,
    molar_burden_count: burden.length, toxicity_count: toxic.length,
    mass_dominant: maxEndpoint(predictions.filter(row => row.concentration_ug_l !== null), 'concentration_ug_l'),
    toxicity_dominant: maxEndpoint(toxic, 'toxicity')
  };
}
