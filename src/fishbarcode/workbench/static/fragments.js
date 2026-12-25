"use strict";

function mountFragmentExperiment(container, comparison, speciesLabel) {
  container.innerHTML = `<section class="panel fragment-experiment" aria-labelledby="fragment-title">
    <h2 id="fragment-title">短片段实验</h2>
    <p class="help">选样本，设定起点和长度，看看截取的片段还能不能分清这两种鱼。</p>
    <form class="fragment-form">
      <div class="fragment-controls">
        <div><label for="fragment-sample">测试样本</label><select id="fragment-sample" required></select></div>
        <div><label for="fragment-start">起点</label><input id="fragment-start" type="number" min="1" step="1" required></div>
        <div><label for="fragment-length">长度（bp）</label><input id="fragment-length" type="number" min="1" step="1" required></div>
        <button type="submit" class="primary">运行片段实验</button>
      </div>
      <div class="fragment-slider-row">
        <label for="fragment-slider">拖动起点</label><input id="fragment-slider" type="range" min="1" step="1">
        <output id="fragment-range" for="fragment-start fragment-length"></output>
      </div>
      <p class="fragment-status" role="status"></p>
    </form>
    <div class="fragment-result" aria-live="polite" hidden></div>
  </section>`;

  const form = container.querySelector('form');
  const samples = form.querySelector('#fragment-sample');
  const start = form.querySelector('#fragment-start');
  const length = form.querySelector('#fragment-length');
  const slider = form.querySelector('#fragment-slider');
  const range = form.querySelector('#fragment-range');
  const status = form.querySelector('.fragment-status');
  const submit = form.querySelector('button[type="submit"]');
  const result = container.querySelector('.fragment-result');
  const options = comparison.fragment_samples;
  const controls = [samples, start, length, slider, submit];
  const [left, right] = comparison.species.map(group => group.name);

  for (const [sourceType, label] of [['external', 'GenBank 外部样本'], ['reference', '本地参考样本']]) {
    const group = document.createElement('optgroup');
    group.label = label;
    options.forEach((sample, index) => {
      if (sample.source === sourceType) {
        group.append(new Option(`${sample.id} · ${speciesLabel(sample.species)}`, String(index)));
      }
    });
    if (group.children.length) samples.append(group);
  }

  function updateRange(clampStart) {
    const sample = options[Number(samples.value)];
    if (!sample) return;
    length.max = sample.length;
    const span = length.valueAsNumber;
    const maxStart = span >= 1 && span <= sample.length ? sample.length - span + 1 : sample.length;
    start.max = maxStart;
    slider.max = maxStart;
    if (clampStart && start.valueAsNumber > maxStart) start.value = maxStart;
    slider.value = start.valueAsNumber || 1;
    const end = start.valueAsNumber + span - 1;
    range.textContent = start.validity.valid && length.validity.valid
      ? `${start.value}–${end} / ${sample.length} bp` : `全长 ${sample.length} bp`;
    result.hidden = true;
    status.textContent = '';
  }

  function loadSample() {
    const sample = options[Number(samples.value)];
    start.value = 1;
    length.value = Math.min(sample.length, 100);
    updateRange(false);
  }

  samples.addEventListener('change', loadSample);
  start.addEventListener('input', () => updateRange(false));
  length.addEventListener('input', () => updateRange(true));
  slider.addEventListener('input', () => {
    start.value = slider.value;
    updateRange(false);
  });
  form.addEventListener('submit', async event => {
    event.preventDefault();
    if (submit.disabled) return;
    const sample = options[Number(samples.value)];
    const params = new URLSearchParams({left, right, sample:sample.id, source:sample.source,
      start:start.value, length:length.value});
    controls.forEach(control => control.disabled = true);
    status.textContent = '正在比对…';
    result.hidden = true;
    try {
      const outcome = await api(`/api/comparison/fragment?${params}`);
      showFragmentOutcome(result, outcome, speciesLabel);
      status.textContent = '';
    } catch (error) {
      status.textContent = error.message;
    } finally {
      controls.forEach(control => control.disabled = false);
    }
  });

  if (options.length) {
    const example = options.findIndex(sample => sample.id === 'HQ611138.1' && sample.source === 'external');
    if (example >= 0) samples.value = String(example);
    loadSample();
  } else {
    controls.forEach(control => control.disabled = true);
    status.textContent = '当前参考库没有可截取的样本。';
  }
}

function showFragmentOutcome(container, outcome, speciesLabel) {
  const [left, right] = outcome.groups;
  const messages = {
    tie: '待确认 · 两种鱼得分并列',
    insufficient_coverage: '待确认 · 比对覆盖不足',
  };
  const verdict = messages[outcome.status] || (outcome.correct ? '分对了' : '认成了另一种鱼');
  const expected = speciesLabel(outcome.sample.species);
  const prediction = outcome.prediction && !outcome.correct ? ` → 本次判为 ${speciesLabel(outcome.prediction)}` : '';
  const referenceRange = outcome.anchor_start === null ? '未覆盖共同参考坐标'
    : `对应参考坐标 ${outcome.anchor_start}–${outcome.anchor_end}`;
  const direction = outcome.sample.reverse ? ' · 样本坐标按反向互补后的序列计数' : '';
  const bySamplePosition = new Set(outcome.sites.map(site => site.sample_position));
  const fragment = [...outcome.sequence].map((base, index) => bySamplePosition.has(outcome.start + index)
    ? `<mark>${esc(base)}</mark>` : esc(base)).join('');
  const scores = [left, right].map((group, index) => `<div class="metric">
    <span>${index ? 'B' : 'A'} · ${esc(speciesLabel(group.species))}</span>
    <strong>${group.score ?? '—'}</strong>${outcome.sample.source === 'reference' ? `<small>${group.records} 条评分参考</small>` : ''}</div>`).join('');
  const rows = outcome.sites.map(site => `<tr>
    <td><button type="button" class="text-button comparison-site" data-compare-position="${site.position}" title="在完整对齐图中查看">${site.position}</button></td>
    <td>${site.sample_position}</td><td><code>${esc(site.base)}</code></td>
    <td><code>${esc(site.left)}</code></td><td><code>${esc(site.right)}</code></td></tr>`).join('');
  const table = rows ? `<div class="table-scroll fragment-sites"><table>
    <thead><tr><th scope="col">参考坐标</th><th scope="col">样本坐标</th><th scope="col">片段碱基</th><th scope="col">A 碱基</th><th scope="col">B 碱基</th></tr></thead>
    <tbody>${rows}</tbody></table></div>` : '';
  const explanation = outcome.groups.some(group => group.records === 0)
    ? '移除测试样本后，其中一组没有剩余参考序列，无法评分。'
    : `每组取覆盖片段至少 ${outcome.minimum_coverage_percent}% 的最高比对分。${
        outcome.sample.source === 'reference' ? '测试样本自身不参与评分。' : ''}`;
  container.innerHTML = `<div class="fragment-outcome">
    <h3>${verdict}</h3><p>样本鱼种：${esc(expected + prediction)}</p>
    <div class="fragment-scores">${scores}</div>
    ${outcome.status === 'insufficient_coverage' ? `<p class="help">${explanation}</p>` :
      `<details class="fragment-scoring"><summary>评分说明</summary><p class="help">${explanation}</p></details>`}
    <h3>保留 ${outcome.sites.length} / ${outcome.total_sites} 个参考差异位点</h3>
    <p class="detail-sub">${referenceRange}${direction}</p>
    ${table}
    <details class="fragment-sequence"><summary>查看片段序列</summary><code>${fragment}</code></details>
  </div>`;
  container.hidden = false;
}
