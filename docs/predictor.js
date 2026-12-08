const element = id => document.getElementById(id);
const metricFields = {
  concentration: ['concentration_ug_l', 'µg L⁻¹'],
  yield: ['yield_mol_per_mol', 'mol mol⁻¹'],
  toxicity: ['toxicity', 'C / LC₅₀']
};
const plannedPresets = [...document.querySelectorAll('#predictor-presets button')];
const conditionInputs = [...document.querySelectorAll('#predictor-form [data-condition]')];
const disinfectant = element('predictor-disinfectant');
const catalogueSelect = element('predictor-catalogue');
const customSmiles = element('predictor-smiles');
const status = element('predictor-state');
const copyButton = element('predictor-copy');
const shortNumber = new Intl.NumberFormat('en', {maximumSignificantDigits: 4});

function displayNumber(value) {
  if (!Number.isFinite(value)) return '—';
  return value !== 0 && (Math.abs(value) < 0.001 || Math.abs(value) >= 1e5)
    ? value.toExponential(2) : shortNumber.format(value);
}

function create(tag, text, className) {
  const result = document.createElement(tag);
  if (text != null) result.textContent = text;
  if (className) result.className = className;
  return result;
}

async function localJson(name) {
  const response = await fetch(new URL(name, import.meta.url));
  if (!response.ok) throw new Error(`${name} returned HTTP ${response.status}`);
  return response.json();
}

let catalogue;
let bySmiles;
let activePrecursor = '';
let selectedEndpoint = '';
let modelsReady;
let loading;
let needsRender = false;

function labelFor(entry) {
  return entry.name || entry.smiles;
}

function fillCatalogue() {
  if (!catalogue) return;
  const query = element('predictor-search').value.trim().toLowerCase();
  const matches = catalogue.precursors.filter(item =>
    [item.name, item.smiles, item.category].some(text => String(text ?? '').toLowerCase().includes(query)));
  const prompt = matches.length ? `Choose from ${matches.length} precursors` : 'No matches';
  catalogueSelect.replaceChildren(new Option(prompt, ''), ...matches.map(item =>
    new Option(labelFor(item), item.smiles)));
  if (matches.some(item => item.smiles === activePrecursor)) catalogueSelect.value = activePrecursor;
}

function setPrecursor(smiles, clearSearch = false) {
  activePrecursor = smiles;
  if (clearSearch) element('predictor-search').value = '';
  customSmiles.value = '';
  fillCatalogue();
  renderSoon();
}

function showCommand(smiles, conditions) {
  const output = element('predictor-command');
  const hasSafeSmiles = /^[A-Za-z0-9@+\-()[\]%=#$\\\/.:*<>~]+$/.test(smiles);
  if (conditions && hasSafeSmiles) {
    const args = Object.entries(conditions)
      .filter(([, value]) => value !== null)
      .map(([key, value]) => `--${key.replaceAll('_', '-')} ${value}`);
    output.textContent = `python src/formation_predict.py --smiles '${smiles}' --disinfectant ${disinfectant.value} ${args.join(' ')}`;
  } else {
    output.textContent = '';
  }
  copyButton.disabled = !output.textContent;
  element('predictor-copy-status').textContent = '';
  if (!smiles || hasSafeSmiles) {
    element('predictor-cli-note').textContent = 'Run locally from the repository root. The CLI selects Tweedie or Extra Trees for each endpoint.';
  } else {
    element('predictor-cli-note').textContent = 'Enter a plain SMILES without spaces or quote characters to generate a copyable command.';
  }
}

function readConditions() {
  const conditions = {};
  for (const input of conditionInputs) {
    if (!input.validity.valid) {
      return {error: `Check the value for ${input.labels[0].textContent.trim()}.`};
    }
    const value = input.value === '' ? null : Number(input.value);
    if (input.id === 'predictor-concentration' && (value === null || value <= 0)) {
      return {error: 'Enter a positive precursor concentration.'};
    }
    conditions[input.dataset.condition] = value;
  }
  return {conditions};
}

function detailFor(result, metric) {
  const [field, units] = metricFields[metric];
  const detail = element('predictor-endpoint-detail');
  if (!result.known_precursor_for_endpoint) {
    detail.textContent = `${result.endpoint} · ${result.name}. Use the local Extra Trees transfer route for this precursor–endpoint pair.`;
    return;
  }
  const value = result[field] == null
    ? 'No reference CHO LC₅₀ is available.'
    : `${displayNumber(result[field])} ${units}.`;
  const domain = {
    outside_marginal_range: 'Outside the measured marginal ranges.',
    incompletely_assessed: 'Marginal range check is incomplete.',
    within_marginal_ranges: 'Within the measured marginal ranges.'
  }[result.marginal_domain];
  detail.textContent = `${result.endpoint} · ${result.name}. ${value} ${domain}`;
}

function drawRows(predictions, metric) {
  const list = element('predictor-bars');
  list.dataset.metric = metric;
  const [field, units] = metricFields[metric];
  const maxValue = Math.max(0, ...predictions.map(row => row[field] ?? 0));
  if (!predictions.some(row => row.endpoint === selectedEndpoint)) {
    selectedEndpoint = predictions.find(row => row[field] != null)?.endpoint || '';
  }
  const rows = predictions.map(row => {
    const value = row[field];
    const button = create('button', null, 'predictor-row');
    button.type = 'button';
    button.dataset.endpoint = row.endpoint;
    button.setAttribute('aria-pressed', String(row.endpoint === selectedEndpoint));
    const shown = !row.known_precursor_for_endpoint ? 'CLI' : displayNumber(value);
    const spoken = !row.known_precursor_for_endpoint ? 'Extra Trees in local CLI'
      : value == null ? 'CHO LC50 unavailable' : `${shown} ${units}`;
    button.setAttribute('aria-label', `${row.endpoint} (${row.name}): ${spoken}`);
    if (value == null) button.toggleAttribute('data-missing', true);
    const track = create('span', null, 'predictor-bar-track');
    track.setAttribute('aria-hidden', 'true');
    const fill = create('i');
    fill.style.width = `${value != null && maxValue > 0 ? 100 * value / maxValue : 0}%`;
    track.append(fill);
    button.append(create('span', row.endpoint), track, create('strong', shown));
    button.addEventListener('click', () => {
      selectedEndpoint = row.endpoint;
      for (const item of list.children) {
        item.setAttribute('aria-pressed', String(item.dataset.endpoint === row.endpoint));
      }
      detailFor(row, metric);
    });
    return button;
  });
  list.replaceChildren(...rows);
  const selected = predictions.find(row => row.endpoint === selectedEndpoint);
  if (selected) detailFor(selected, metric);
}

function domainSummary(known) {
  const outside = known.filter(row => row.outside_features.length);
  const incompletelyAssessed = known.filter(row => row.marginal_domain === 'incompletely_assessed');
  const explanation = element('predictor-domain');
  explanation.hidden = !known.length;
  const missing = [...new Set(known.flatMap(row => [...row.missing_features, ...row.unavailable_bounds]))];
  const items = outside.map(row => create('p',
    `${row.endpoint}: ${row.outside_features.join(', ')} outside the frozen marginal ranges.`, 'hint'));
  if (missing.length) items.push(create('p', `Unassessed inputs: ${missing.join(', ')}.`, 'hint'));
  if (!items.length) items.push(create('p', 'All assessed inputs fall within their marginal ranges.', 'hint'));
  element('predictor-domain-list').replaceChildren(...items);
  return [
    outside.length && `${outside.length} outside one or more marginal ranges`,
    incompletelyAssessed.length && `${incompletelyAssessed.length} with incomplete range checks`
  ].filter(Boolean);
}

function clearResults(message) {
  status.textContent = message;
  for (const id of ['predictor-b', 'predictor-t', 'predictor-coverage']) element(id).textContent = '—';
  for (const id of ['predictor-dominance', 'predictor-bars', 'predictor-endpoint-detail']) {
    element(id).replaceChildren();
  }
  element('predictor-domain').hidden = true;
}

function render() {
  needsRender = false;
  if (!catalogue) return;
  const smiles = customSmiles.value.trim() || activePrecursor;
  const {conditions, error} = readConditions();
  showCommand(smiles, conditions);
  for (const button of plannedPresets) {
    button.setAttribute('aria-pressed', String(button.dataset.smiles === smiles));
  }
  if (error) return clearResults(error);
  const precursor = bySmiles.get(smiles);
  if (!precursor) {
    const example = catalogue.example_names?.[smiles];
    return clearResults(`${example || 'This SMILES'} is outside the browser catalogue. Use the local CLI to standardize it and score the appropriate transfer routes.`);
  }
  if (!modelsReady) return;
  try {
    const result = modelsReady.engine.scoreCatalog(precursor, conditions, disinfectant.value, modelsReady.assets);
    const known = result.predictions.filter(row => row.known_precursor_for_endpoint);
    const flags = domainSummary(known);
    const mainStatus = `${labelFor(precursor)} · ${result.known_count} browser predictions, ${result.predictions.length - result.known_count} local transfer routes.`;
    status.textContent = flags.length ? `${mainStatus} Of the browser predictions, ${flags.join('; ')}.` : mainStatus;
    element('predictor-b').textContent = result.molar_burden_count
      ? `${displayNumber(result.burden_umol_l)} (${result.molar_burden_count}/19)` : '—';
    element('predictor-t').textContent = result.toxicity_count
      ? `${displayNumber(result.toxicity_index)} (${result.toxicity_count}/18)` : '—';
    element('predictor-coverage').textContent = `${result.known_count}/20`;
    element('predictor-dominance').textContent = `Highest mass concentration: ${result.mass_dominant ?? '—'}. Largest T contributor: ${result.toxicity_dominant ?? '—'}.`;
    drawRows(result.predictions, element('predictor-metric').value);
  } catch (error) {
    clearResults(`Prediction unavailable. ${error.message}`);
  }
}

function renderSoon() {
  if (!needsRender) {
    needsRender = true;
    requestAnimationFrame(render);
  }
}

function activatePredictor() {
  if (!loading) {
    status.textContent = 'Loading the frozen catalogue and condition models…';
    const catalogRequest = localJson('./precursors.json').then(data => {
      catalogue = data;
      bySmiles = new Map(data.precursors.map(entry => [entry.smiles, entry]));
      activePrecursor = data.presets[0];
      plannedPresets.forEach((button, i) => {
        button.dataset.smiles = data.presets[i] ?? '';
        button.disabled = !button.dataset.smiles;
        button.toggleAttribute('data-local-only', !bySmiles.has(button.dataset.smiles));
      });
      fillCatalogue();
      renderSoon();
      return data;
    });
    loading = Promise.all([catalogRequest, localJson('./tweedie_trees.json'), import('./predictor-engine.js?v=r1-5')])
      .then(([data, trees, engine]) => {
        modelsReady = {engine, assets: engine.preparePredictor(trees, data)};
        renderSoon();
      })
      .catch(error => clearResults(`Could not load the live predictor. ${error.message}`));
  }
}

function syncRange(fieldId) {
  const field = element(fieldId);
  const slider = element(`${fieldId}-slider`);
  slider.addEventListener('input', () => { field.value = slider.value; });
  field.addEventListener('input', () => {
    if (field.value === '' || !field.validity.valid) return;
    if (fieldId === 'predictor-time') slider.max = Math.max(168, Math.ceil(Number(field.value)));
    slider.value = field.value;
  });
}

function drawValidationSpecies(data) {
  const fallback = element('validation-species-status');
  const series = data.means[element('lod').value];
  if (!Array.isArray(series) || series.map(item => item.scenario).join(',') !== 'S1,S2,S3,S4') {
    throw new Error('Expected four ordered scenario means.');
  }
  const rows = data.endpoints.map((endpoint, index) => {
    const values = series.map(scenario => scenario.values[index]);
    const max = Math.max(...values.filter(Number.isFinite), 0);
    const row = create('tr');
    const label = create('th', endpoint.id);
    label.scope = 'row';
    label.append(create('span', endpoint.group, 'validation-species-group'));
    row.append(label);
    values.forEach((value, i) => {
      const cell = create('td');
      const track = create('span', null, 'validation-species-bar');
      track.setAttribute('aria-hidden', 'true');
      const fill = create('i', null, `regime-${series[i].scenario.toLowerCase()}`);
      fill.style.width = `${max > 0 && Number.isFinite(value) ? 100 * value / max : 0}%`;
      track.append(fill);
      cell.append(create('span', displayNumber(value)), track);
      row.append(cell);
    });
    return row;
  });
  element('validation-species-table').tBodies[0].replaceChildren(...rows);
  fallback.textContent = '';
}

let speciesRequest;
function updateValidation() {
  const species = element('validation-view').value === 'species';
  element('validation-aggregate').hidden = species;
  element('validation-species').hidden = !species;
  if (species) {
    speciesRequest ??= localJson('./validation_species.json');
    speciesRequest.then(drawValidationSpecies).catch(error => {
      element('validation-species-status').textContent = `Could not load the scenario means. ${error.message}`;
      speciesRequest = undefined;
    });
  }
}

element('predictor-form').addEventListener('submit', event => event.preventDefault());
element('predictor-form').addEventListener('input', renderSoon);
element('predictor-form').addEventListener('change', renderSoon);
element('predictor-form').addEventListener('focusin', activatePredictor, {once: true});
element('predictor-search').addEventListener('input', fillCatalogue);
catalogueSelect.addEventListener('change', () => {
  if (catalogueSelect.value) setPrecursor(catalogueSelect.value);
});
for (const button of plannedPresets) {
  button.addEventListener('click', () => {
    if (button.dataset.smiles) setPrecursor(button.dataset.smiles, true);
  });
}
syncRange('predictor-ph');
syncRange('predictor-time');
element('predictor-metric').addEventListener('change', renderSoon);
copyButton.addEventListener('click', async () => {
  const output = element('predictor-command');
  const copyStatus = element('predictor-copy-status');
  try {
    await navigator.clipboard.writeText(output.textContent);
    copyStatus.textContent = 'Copied.';
  } catch {
    const range = document.createRange();
    range.selectNodeContents(output);
    window.getSelection().removeAllRanges();
    window.getSelection().addRange(range);
    copyStatus.textContent = 'Command selected. Copy it with your keyboard.';
  }
});
element('validation-view').addEventListener('change', updateValidation);
element('lod').addEventListener('change', updateValidation);
if ('IntersectionObserver' in window) {
  const observer = new IntersectionObserver(entries => {
    if (entries.some(entry => entry.isIntersecting)) {
      activatePredictor();
      observer.disconnect();
    }
  });
  observer.observe(element('predictor'));
} else {
  window.addEventListener('load', activatePredictor, {once: true});
}
