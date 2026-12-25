"use strict";

const comparisonForm = $('#comparison-form');
const comparisonStatus = $('#comparison-status');
const comparisonResult = $('#comparison-result');
const comparisonFields = [$('#compare-left'), $('#compare-right')];
const comparisonButton = $('#compare-submit');
const comparisonPresets = [...comparisonForm.querySelectorAll('[data-compare-left]')];
const comparisonHistoryList = $('#comparison-history-list');
const comparisonHistoryKey = 'coi-comparison-history-v1';
const comparisonHistoryLimit = 20;
const comparisonLabels = new Map();
const comparisonNames = new Map();
const comparisonChinese = new Map();
const exampleChinese = new Map([
  ['Salmo salar', '大西洋鲑'], ['Oncorhynchus mykiss', '虹鳟'],
  ['Thunnus albacares', '黄鳍金枪鱼'], ['Thunnus obesus', '大眼金枪鱼'],
]);
const comparisonWidth = 48;
let comparisonCatalog;
let comparisonValidation;

function readComparisonHistory() {
  try {
    const records = JSON.parse(localStorage.getItem(comparisonHistoryKey) || '[]');
    if (Array.isArray(records)) {
      return records.filter(record => record && typeof record.left === 'string' &&
        typeof record.right === 'string' && Number.isFinite(record.completedAt) &&
        Number.isInteger(record.differences)).slice(0, comparisonHistoryLimit);
    }
  } catch {
    // The current page can still keep history if browser storage is unavailable.
  }
  return [];
}

let comparisonHistory = readComparisonHistory();

function renderComparisonHistory() {
  if (!comparisonHistory.length) return;
  comparisonHistoryList.innerHTML = comparisonHistory.map((record, index) => `
    <div class="comparison-history-row">
      <div>
        <strong>${esc(comparisonLabels.get(record.left) || record.left)} × ${esc(comparisonLabels.get(record.right) || record.right)}</strong>
        <small>${esc(date(record.completedAt))} · ${record.differences} 个固定差异位点</small>
      </div>
      <button type="button" class="secondary" data-comparison-history="${index}">重新对比</button>
    </div>`).join('');
}

function saveComparisonHistory(left, right, differences) {
  const previous = [...comparisonHistory, ...readComparisonHistory()];
  const record = { left, right, differences, completedAt: Date.now() };
  const pairs = new Map();
  for (const item of [record, ...previous.sort((a, b) => b.completedAt - a.completedAt)]) {
    const key = JSON.stringify([item.left, item.right]);
    if (!pairs.has(key)) pairs.set(key, item);
  }
  comparisonHistory = [...pairs.values()].slice(0, comparisonHistoryLimit);
  try {
    localStorage.setItem(comparisonHistoryKey, JSON.stringify(comparisonHistory));
  } catch {
    // Keep the current page usable when browser storage is disabled or full.
  }
  renderComparisonHistory();
}

function loadComparisonCatalog() {
  if ($('#comparison').hidden || comparisonCatalog) return;
  comparisonValidation ||= api('/static/comparison-validation.json').catch(() => null);
  comparisonStatus.textContent = '正在读取鱼种列表…';
  comparisonCatalog = Promise.all([api('/api/species'), fishProfilesReady]).then(([catalog, profiles]) => {
    for (const { name } of catalog.species) {
      const chinese = exampleChinese.get(name) || profiles.get(name)?.zh;
      const label = chinese ? `${chinese} · ${name}` : name;
      comparisonLabels.set(name, label);
      comparisonNames.set(name.toLowerCase(), name);
      comparisonNames.set(label.toLowerCase(), name);
      if (chinese) comparisonChinese.set(chinese, comparisonChinese.has(chinese) ? null : name);
    }
    const list = $('#comparison-species');
    list.replaceChildren(...Array.from(comparisonLabels.values(), label => new Option(label, label)));
    for (const control of [...comparisonFields, comparisonButton, ...comparisonPresets]) control.disabled = false;
    for (const button of comparisonPresets) {
      button.hidden = !comparisonLabels.has(button.dataset.compareLeft) || !comparisonLabels.has(button.dataset.compareRight);
    }
    renderComparisonHistory();
    comparisonStatus.textContent = '';
  }).catch(error => {
    comparisonCatalog = null;
    comparisonStatus.textContent = `${error.message} 请重新进入本页重试。`;
  });
}

function comparisonName(value) {
  const normalized = value.trim().replace(/\s+/g, ' ').toLowerCase();
  return comparisonNames.get(normalized) || comparisonChinese.get(normalized);
}

function comparisonTrack(track, start, end, sites) {
  return Array.from(track.slice(start, end), (base, index) => sites.has(start + index + 1)
    ? `<mark data-site="${start + index + 1}">${esc(base)}</mark>` : esc(base)).join('');
}

function renderComparisonValidation(result, validation) {
  if (validation?.snapshot_sha256 !== result.snapshot_sha256) return '';
  const names = new Set(result.species.map(species => species.name));
  const tested = validation.comparisons.find(item => item.anchor === result.anchor.id &&
    item.diagnostic_count === result.diagnostic_count && names.has(item.left) && names.has(item.right));
  if (!tested) return '';
  const rows = tested.observations.map(sample => `<tr>
    <td><a href="https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(sample.accession)}" target="_blank" rel="noopener noreferrer">${esc(sample.accession)}</a></td>
    <td>${esc(comparisonLabels.get(sample.species) || sample.species)}</td>
    <td>${sample.matching_sites} / ${tested.diagnostic_count}</td>
    <td>${sample.disagreements.map(site => `${site.position}（${esc(site.reference)}→${esc(site.external)}）`).join('、') || '—'}</td>
    <td>${sample.uncovered_positions.length}</td></tr>`).join('');
  return `<details class="panel comparison-validation">
    <summary>外部序列验证（${tested.observations.length} 条 GenBank 样本）</summary>
    <div class="table-scroll"><table>
      <thead><tr><th scope="col">GenBank 登录号</th><th scope="col">来源鱼种</th><th scope="col">一致位点</th><th scope="col">冲突位置（参考→样本）</th><th scope="col">未覆盖位点</th></tr></thead>
      <tbody>${rows}</tbody></table></div>
  </details>`;
}

function renderComparison(result, validation) {
  const [left, right] = result.species;
  const positions = new Set(result.sites.map(site => site.position));
  const blocks = [];
  for (let start = 0; start < result.anchor.length; start += comparisonWidth) {
    const end = Math.min(start + comparisonWidth, result.anchor.length);
    blocks.push(`<div class="comparison-block" data-compare-block="${start}" tabindex="-1">
      <div class="comparison-coordinates">${start + 1}–${end}</div>
      <div class="comparison-dna-row"><span aria-label="第一种鱼">A</span><code>${comparisonTrack(left.track, start, end, positions)}</code></div>
      <div class="comparison-dna-row"><span aria-label="第二种鱼">B</span><code>${comparisonTrack(right.track, start, end, positions)}</code></div>
    </div>`);
  }
  const table = result.sites.length ? `<div class="table-scroll comparison-table"><table>
    <thead><tr><th scope="col">参考坐标</th><th scope="col">A 碱基</th><th scope="col">B 碱基</th></tr></thead>
    <tbody>${result.sites.map(({position, left, right}) => `<tr>
      <td><button type="button" class="text-button comparison-site" data-compare-position="${position}" aria-label="跳到第 ${position} 位">${position}</button></td>
      <td><code>${esc(left)}</code></td><td><code>${esc(right)}</code></td></tr>`).join('')}</tbody>
    </table></div>` : '<p class="help">共同覆盖区域未发现固定差异。</p>';
  const labels = [left, right].map((group, index) => {
    const name = comparisonLabels.get(group.name) || group.name;
    return `<div class="comparison-fish">
      <div class="comparison-fish-header"><span class="comparison-id">${index ? 'B' : 'A'}</span>
        <div><strong>${esc(name)}</strong><small>${group.records} 条参考序列</small></div></div>
      <div class="comparison-fish-media">${fishImage(group.name, { caption: null, name })}</div>
    </div>`;
  }).join('');
  const shortOverlap = result.comparable_positions * 2 < result.anchor.length
    ? '<p class="comparison-caution">共同覆盖较短，差异仅代表重叠区域。</p>' : '';
  const singleReference = Math.min(left.records, right.records) === 1
    ? '<p class="comparison-caution">有一组仅 1 条参考，组内差异仍待验证。</p>' : '';
  comparisonResult.innerHTML = `<section class="panel comparison-summary" aria-label="对比结果">
    <div class="comparison-groups">${labels}</div>
    <div class="comparison-metrics">
      <div class="metric"><strong>${result.diagnostic_count}</strong><span>个固定差异位点</span></div>
      <div class="metric"><strong>${result.comparable_positions}<small> / ${result.anchor.length} bp</small></strong><span>共同可比较位置</span></div>
    </div>
    <p class="detail-sub">固定差异指同种鱼的参考序列一致，两种鱼之间不同的位置。</p>
    ${shortOverlap}${singleReference}
  </section>
  <div class="comparison-fragment"></div>
  <div class="comparison-layout">
    <section class="panel comparison-alignment" aria-labelledby="comparison-alignment-title">
      <h2 id="comparison-alignment-title">COI 序列对齐</h2>
      <p class="help"><mark>高亮</mark>表示差异 · <code>N</code> 表示组内有变化 · <code>.</code> 表示缺失或模糊</p>
      <p class="detail-sub">参考序列 <code>${esc(result.anchor.id)}</code></p>
      <div class="comparison-blocks" tabindex="0" aria-label="可滚动的 COI 序列对齐图">${blocks.join('')}</div>
    </section>
    <section class="panel comparison-positions" aria-labelledby="comparison-sites-title">
      <h2 id="comparison-sites-title">差异位置</h2>
      ${result.sites.length ? '<p class="help">点击坐标跳到对齐图。</p>' : ''}
      ${table}
    </section>
  </div>${renderComparisonValidation(result, validation)}`;
  watchFishImageErrors(comparisonResult);
  mountFragmentExperiment(comparisonResult.querySelector('.comparison-fragment'), result,
    name => comparisonLabels.get(name) || name);
  comparisonResult.hidden = false;
}

comparisonForm.addEventListener('submit', async event => {
  event.preventDefault();
  if (comparisonButton.disabled) return;
  const [left, right] = comparisonFields.map(input => comparisonName(input.value));
  comparisonResult.hidden = true;
  if (!left || !right || left === right) {
    comparisonStatus.textContent = left && right ? '请选择两种不同的鱼。' : '请从列表选择鱼种，或输入完整学名。';
    return;
  }
  const controls = [...comparisonFields, comparisonButton, ...comparisonPresets];
  controls.forEach(control => control.disabled = true);
  comparisonHistoryList.inert = true;
  comparisonStatus.textContent = '正在对齐两组 COI 序列…';
  try {
    const params = new URLSearchParams({left, right});
    const [result, validation] = await Promise.all([
      api(`/api/comparison?${params}`), comparisonValidation, fishPhotosReady,
    ]);
    renderComparison(result, validation);
    saveComparisonHistory(left, right, result.diagnostic_count);
    comparisonStatus.textContent = '';
  } catch (error) {
    comparisonStatus.textContent = error.message;
  } finally {
    controls.forEach(control => control.disabled = false);
    comparisonHistoryList.inert = false;
  }
});

for (const button of comparisonPresets) {
  button.addEventListener('click', () => {
    comparisonFields[0].value = comparisonLabels.get(button.dataset.compareLeft);
    comparisonFields[1].value = comparisonLabels.get(button.dataset.compareRight);
    comparisonForm.requestSubmit();
  });
}
comparisonHistoryList.addEventListener('click', event => {
  const button = event.target.closest('[data-comparison-history]');
  if (!button || comparisonButton.disabled) return;
  const record = comparisonHistory[Number(button.dataset.comparisonHistory)];
  if (!record) return;
  for (const [index, name] of [record.left, record.right].entries()) {
    comparisonFields[index].value = comparisonLabels.get(name) || name;
  }
  comparisonFields[0].focus();
  comparisonForm.requestSubmit();
});
comparisonResult.addEventListener('click', event => {
  const button = event.target.closest('[data-compare-position]');
  if (!button) return;
  const position = Number(button.dataset.comparePosition);
  const start = Math.floor((position - 1) / comparisonWidth) * comparisonWidth;
  const block = comparisonResult.querySelector(`[data-compare-block="${start}"]`);
  comparisonResult.querySelectorAll('.comparison-current-site').forEach(mark => mark.classList.remove('comparison-current-site'));
  const marks = block.querySelectorAll(`[data-site="${position}"]`);
  marks.forEach(mark => mark.classList.add('comparison-current-site'));
  block.scrollIntoView({ block: 'center' });
  marks[1]?.scrollIntoView({ block: 'nearest', inline: 'center' });
  block.focus({ preventScroll: true });
});
window.addEventListener('hashchange', loadComparisonCatalog);
renderComparisonHistory();
loadComparisonCatalog();
