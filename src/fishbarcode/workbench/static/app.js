"use strict";
const $ = (selector) => document.querySelector(selector);
const esc = (value) => String(value ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const state = {reference:null, job:null, key:null, jobs:[], search:"", filter:"all", detailTab:"evidence"};
const methods = {blast:"BLAST 规则",rf_base:"随机森林",lr_base:"逻辑回归"};
const stages = {queued:"等待运行",preparing:"准备参考库",searching:"正在比对序列",scoring:"整理结果",completed:"分析完成",failed:"分析失败",interrupted:"运行中断"};
const verdicts = {supported:"证据支持当前候选",unresolved:"证据不足，保留待定",rejected:"不支持当前候选"};
const reasons = {no_hit_under_search_settings:"当前设置下无命中",identity_below_threshold:"相似度低于阈值",query_coverage_below_threshold:"覆盖度低于阈值",cross_species_top_score_tie:"跨物种最高分并列",model_support_below_threshold:"模型支持分数不足",query_length_outside_development_evaluated_range:"长度超出已评估范围",ambiguity_outside_reference_scope:"模糊碱基超过适用范围",engine_disagreement:"方法间判断不一致",source_label_conflict:"与原始标签冲突",no_observed_diagnostic_sites:"未观察到组间区分位点",runner_up_not_observed:"缺少可用于确认分差的次选鱼种",species_score_margin_below_threshold:"前两种鱼的比对得分过于接近"};
const percent = (n, digits=1) => n == null ? "—" : `${(n*100).toFixed(digits)}%`;
const date = (value) => new Date(value).toLocaleString("zh-CN",{hour12:false});
let noticeTimer, openGeneration=0;
function notify(message, error=false) {
  $("#notice").textContent=message; $("#notice").className=error?"error":""; $("#notice").hidden=false;
  clearTimeout(noticeTimer); noticeTimer=setTimeout(()=>$("#notice").hidden=true,error?10000:4500);
}
async function api(path, options={}) {
  const response=await fetch(path,{...options,headers:{"Content-Type":"application/json",...options.headers}});
  if(!response.ok){let body;try{body=await response.json();}catch{body={detail:`请求失败 (${response.status})`};}
    const message=Array.isArray(body.detail)?body.detail.map(x=>`${x.loc?.at(-1)}: ${x.msg}`).join("；"):body.detail;
    throw new Error(message || "请求失败，请查看本地日志。");}
  return response.json();
}
const fishProfilesReady = Promise.all(['/static/fish-profiles-expanded.json', '/static/fish-profiles.json'].map(path =>
  api(path).then(data => Object.entries(data.species)).catch(() => [])))
  .then(lists => new Map(lists.flat()));
let fishProfiles = new Map();
let fishImages = new Map();
let fishPhotoGalleries = new Map();
let fishPhotoSources = new Map();
const fishPhotosReady = Promise.all([
  api('/static/fish-images.json').then(data => { fishImages = new Map(Object.entries(data)); }).catch(() => {}),
  api('/static/fish-photo-galleries.json').then(data => { fishPhotoGalleries = new Map(Object.entries(data.species)); }).catch(() => {}),
  api('/static/fish-photo-sources.json').then(data => { fishPhotoSources = new Map(Object.entries(data.species)); }).catch(() => {}),
]);

function fishLabel(scientificName, emptyLabel = '物种待定') {
  if (!scientificName) return esc(emptyLabel);
  const name = fishProfiles.get(scientificName)?.zh;
  return `${name ? `<span class="fish-name-zh">${esc(name)}</span> ` : ''}<em class="fish-name-latin">${esc(scientificName)}</em>`;
}

function fishProfile(scientificName) {
  const profile = fishProfiles.get(scientificName);
  if (!profile) return '';
  const sources = profile.sources.map(({label, url}) =>
    `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(label)}</a>`).join(' · ');
  const sourceName = profile.source_scientific_name ? ` · 来源学名 <em>${esc(profile.source_scientific_name)}</em>` : '';
  return `<div class="fish-profile"><p>${esc(profile.intro)}</p><small>资料来源 ${sources}${sourceName}</small></div>`;
}

function fishImage(scientificName, { caption = '参考照片', name = fishProfiles.get(scientificName)?.zh || scientificName } = {}) {
  if (!scientificName) return '';
  const photo = fishImages.get(scientificName);
  const galleryCode = fishPhotoGalleries.get(scientificName);
  const galleryUrl = Number.isSafeInteger(galleryCode) && galleryCode > 0
    ? `https://www.fishbase.se/photos/ThumbnailsSummary.php?ID=${galleryCode}` : null;
  const fallbackUrl = galleryUrl || photo?.source || fishPhotoSources.get(scientificName);
  const fallbackText = galleryUrl ? '查看 FishBase 物种图库' : '查看来源图片';
  const unavailable = fallbackUrl
    ? `<p class="fish-photo-note"><a href="${esc(fallbackUrl)}" target="_blank" rel="noopener noreferrer">${fallbackText}</a></p>`
    : '<p class="fish-photo-note">暂无已核实的物种图片。</p>';
  if (!photo) return unavailable;
  const license = photo.license_url
    ? `<a href="${esc(photo.license_url)}" target="_blank" rel="noopener noreferrer">${esc(photo.license)}</a>`
    : esc(photo.license);
  const usage = photo.license.startsWith('CC BY-NC') ? '（仅非商业使用）' : '';
  return `<figure class="fish-photo"><img class="result-fish-image" src="/static/fish-images/${encodeURIComponent(photo.file)}" width="${esc(photo.width)}" height="${esc(photo.height)}" alt="${esc(name)}的参考照片" decoding="async">
    <figcaption>${caption ? `<span class="fish-photo-label">${esc(caption)}</span>` : ''}<span>${esc(photo.credit)} · ${license}${usage} · <a href="${esc(photo.source)}" target="_blank" rel="noopener noreferrer">原图</a> · 已缩放</span></figcaption>
    </figure><div class="fish-photo-unavailable" hidden>${unavailable}</div>`;
}

function watchFishImageErrors(root) {
  for (const image of root.querySelectorAll('.result-fish-image')) {
    const figure = image.closest('figure');
    const showUnavailable = () => {
      figure.hidden = true;
      figure.nextElementSibling.hidden = false;
    };
    image.addEventListener('error', showUnavailable, {once: true});
    if (image.complete && !image.naturalWidth) showUnavailable();
  }
}

function candidateLabel(scientificName) {
  const label = fishLabel(scientificName);
  if (!fishProfiles.has(scientificName)) return label;
  return `<details class="fish-candidate"><summary>${label}</summary>${fishProfile(scientificName)}</details>`;
}
let activeDestination;
let pageEntrance;
const reducedPageMotion = matchMedia('(prefers-reduced-motion: reduce)');
reducedPageMotion.addEventListener('change', event => {
  if (event.matches) pageEntrance?.cancel();
});

function page() {
  const destination = location.hash.slice(1);
  const runId = /^result\/([\da-f-]{36})$/i.exec(destination)?.[1];
  const name = runId ? 'result'
    : ['comparison', 'history'].includes(destination) ? destination
    : ['about', 'models', 'reference'].includes(destination) ? 'about'
    : 'analysis';
  document.querySelectorAll('.page').forEach(element => { element.hidden = element.id !== name; });
  document.querySelectorAll('nav a').forEach(link => {
    const active = link.dataset.page === (runId ? 'history' : name);
    link.classList.toggle('active', active);
    if (active) link.setAttribute('aria-current', 'page');
    else link.removeAttribute('aria-current');
  });
  const labels = {analysis:'识别鱼类',comparison:'DNA 对比',history:'分析记录',result:'识别结果',about:'关于'};
  $('#breadcrumb').textContent = `工作台 / ${labels[name]}`;
  window.scrollTo(0, 0);
  const nextDestination = runId ? `result/${runId}` : name;
  if (activeDestination !== nextDestination) {
    pageEntrance?.cancel();
    if (activeDestination && !reducedPageMotion.matches) {
      pageEntrance = document.getElementById(name).animate(
        [{ opacity: 0.5, transform: 'translateY(7px)' }, { opacity: 1, transform: 'translateY(0)' }],
        { duration: 260, easing: 'cubic-bezier(.22,.75,.3,1)' },
      );
    }
    activeDestination = nextDestination;
  }
  if (runId) {
    openJob(runId).catch(error => {
      if (location.hash === `#result/${runId}`) {
        $('#results').innerHTML = `<div class="progress-panel"><strong>无法打开识别结果</strong><p>${esc(error.message)}</p></div>`;
      }
    });
  } else {
    openGeneration++;
    if (name === 'history') loadJobs().catch(error => notify(error.message, true));
  }
}
async function loadJobs() {
  state.jobs=await api("/api/runs");
  $("#jobs").innerHTML=state.jobs.length?state.jobs.map(j=>`<a class="job ${state.job?.id===j.id?"selected":""}" href="#result/${encodeURIComponent(j.id)}"><span class="job-title"><span>${esc(j.title)}</span><span class="pill ${j.status==='failed'?'danger':j.status==='succeeded'?'':'neutral'}">${esc(stages[j.stage]||j.status)}</span></span><small>${esc(date(j.created_at))} · ${esc(methods[j.method])}</small></a>`).join(""):`
    <div class="history-empty">
      <span class="history-empty-icon"><svg class="icon" aria-hidden="true"><use href="#icon-analysis"/></svg></span>
      <div><h3>还没有识别记录</h3><p>在识别页上传 COI 序列，或点击「用真实鱼类示例试跑」。</p></div>
      <a class="secondary" href="#analysis">前往识别页</a>
    </div>`;
}
async function openJob(id) {
  const generation=++openGeneration;
  const results = $('#results');
  delete results.dataset.runId;
  results.innerHTML = '<div class="progress-panel"><span class="spinner" aria-hidden="true"></span>正在读取结果…</div>';
  const [job, profiles] = await Promise.all([
    api(`/api/runs/${id}`), fishProfilesReady, fishPhotosReady,
  ]);
  if(generation!==openGeneration)return;
  fishProfiles = profiles;
  state.job=job; state.key=job.result?.queries[0]?.key||null; state.search="";state.filter="all";state.detailTab="evidence";
  renderResults();
}
function renderResults() {
  const job=state.job;const root=$("#results");root.hidden=false;
  root.dataset.runId=job.id;
  const buttons=`${job.status==='succeeded'?`<a class="secondary" href="/api/runs/${job.id}/export">导出证据包</a>`:""}<button class="text-button" id="replay">重新运行此任务</button>`;
  const snapshot = job.result?.manifest?.asset_manifest;
  const snapshotLabel = snapshot ? ` · ${esc(snapshot.title)}（${snapshot.species.toLocaleString('zh-CN')} 种）` : '';
  root.innerHTML=`<div class="result-heading"><div><h1>鱼类识别结果</h1><p class="detail-sub">${esc(job.title)} · ${esc(date(job.created_at))}${snapshotLabel}</p></div><div class="actions">${buttons}</div></div>`;
  if(job.status!=='succeeded'){
    root.insertAdjacentHTML("beforeend",`<div class="progress-panel">${['queued','running'].includes(job.status)?'<span class="spinner" aria-hidden="true"></span>':''}<strong>${esc(stages[job.stage]||job.stage)}</strong>${job.error ? `<p>${esc(job.error)}</p>` : ''}</div>`);return;
  }
  const s=job.result.summary;
  root.insertAdjacentHTML("beforeend",`<div class="stats"><div><strong>${s.total}</strong><span>提交的序列</span></div><div><strong>${s.assigned}</strong><span>给出候选判断</span></div><div><button class="review-count" type="button" data-review-filter><strong>${s.needs_review}</strong><span>有复核提示</span></button></div><div><strong>${new Set(job.reviews.map(r=>r.query_key)).size}</strong><span>已记录复核</span></div></div><div class="results-grid"><section class="panel query-panel"><h2>样本序列</h2><div class="filters"><input id="query-search" placeholder="查找序列或候选鱼种" aria-label="查找序列"><select id="query-filter" aria-label="筛选结果"><option value="all">全部序列</option><option value="needs_review">有复核提示</option><option value="unreviewed">尚未复核</option><option value="reviewed">已有复核</option></select></div><div class="query-list" id="query-list"></div></section><section class="panel detail" id="detail" aria-live="polite"></section></div>`);
  $("#query-search").value=state.search;$("#query-filter").value=state.filter;
  renderQueries();
}
function renderQueries() {
  const job=state.job;
  const qs=job.result.queries.filter(q=>{
    const reviewed=job.reviews.some(r=>r.query_key===q.key);
    const names = [q.methods[job.method].assigned_species, q.source_label, ...q.prediction.candidates.slice(0, 5).map(candidate => candidate.species)];
    const searchable = [q.identifier, ...names.flatMap(name => [name, fishProfiles.get(name)?.zh])].join(' ').toLowerCase();
    return searchable.includes(state.search.trim().toLowerCase())
      && (state.filter==='all'||state.filter==='needs_review'&&q.workflow_status==='needs_review'||state.filter==='reviewed'&&reviewed||state.filter==='unreviewed'&&!reviewed);
  });
  const selectionChanged = !qs.some(q => q.key === state.key);
  if (selectionChanged) {
    state.key = qs[0]?.key ?? null;
    state.detailTab = 'evidence';
  }
  $("#query-list").innerHTML=qs.map(q=>`<button class="query-button ${state.key===q.key?'selected':''}" data-query="${q.key}" aria-pressed="${state.key===q.key}"><span class="query-id">${esc(q.identifier)}<span class="pill ${q.workflow_status==='needs_review'?'warning':''}">${q.workflow_status==='needs_review'?'需复核':'未触发提示'}</span></span><span class="query-species">${fishLabel(q.methods[job.method].assigned_species)}</span><small>${q.length} bp · ${job.reviews.some(r=>r.query_key===q.key)?'已有复核':'尚未复核'}</small></button>`).join("")||'<p class="empty">没有符合条件的序列。</p>';
  if (selectionChanged || !$('#detail').hasChildNodes()) renderDetail();
}
function alignment(hit) {
  if(!hit) return "";
  let text="";
  for(let i=0;i<hit.query_alignment.length;i+=60){
    const q=hit.query_alignment.slice(i,i+60),r=hit.reference_alignment.slice(i,i+60);
    const chars=(s,other)=>[...s].map((c,j)=>c===other[j]?esc(c):`<span class="mismatch">${esc(c)}</span>`).join("");
    text+=`QUERY  ${chars(q,r)}\n       ${[...q].map((c,j)=>c===r[j]?"|":" ").join("")}\nREF    ${chars(r,q)}\n\n`;
  }
  return `<div class="alignment">${text}</div><p class="alignment-caption">黄色标出差异或缺口。参考 ${esc(hit.reference_id)} · 查询 ${hit.query_start}–${hit.query_end} · 参考 ${hit.reference_start}–${hit.reference_end} · ${hit.strand === '-' ? '反向' : '正向'}</p>`;
}
function renderDetail() {
  const job=state.job,q=job.result.queries.find(q=>q.key===state.key);
  if(!q){$("#detail").textContent="选择一条序列查看证据。";return;}
  const primary=q.methods[job.method],top=q.prediction.candidates[0],e=q.evidence;
  const candidate = primary.assigned_species || top?.species;
  const rules = q.methods.blast?.thresholds;
  const methodNote = Object.keys(q.methods).length === 1 && rules
    ? `<p class="footnote">相似度至少 ${rules.identity_percent}%，覆盖度至少 ${percent(rules.coverage_fraction,0)}${rules.species_margin_fraction ? `，前两名相对分差至少 ${percent(rules.species_margin_fraction)}` : ''}。最高分并列时待确认。</p>` : '';
  const history=job.reviews.filter(r=>r.query_key===q.key);
  $("#detail").innerHTML=`<h2>${esc(q.identifier)}</h2><div class="detail-sub">${q.length} bp · 模糊碱基 ${percent(q.ambiguity_fraction)}${q.source_label?` · 原始标签：${fishLabel(q.source_label)}`:''}</div>
    <div class="decision-card ${q.workflow_status==='needs_review'?'warning':''}">
      <div class="decision-summary"><small>${primary.assigned_species?'候选鱼种':top?'待确认 · 最接近的鱼种':'匹配结果'}</small><strong>${fishLabel(candidate, '未找到匹配鱼种')}</strong>${fishProfile(candidate)}</div>
      ${fishImage(candidate, { caption: primary.assigned_species ? '参考照片' : '候选鱼种照片' })}
    </div>
    <div class="metrics"><div class="metric"><strong>${top?top.identity_percent.toFixed(3)+'%':'—'}</strong><small>首选相似度</small></div><div class="metric"><strong>${percent(top?.query_coverage_fraction)}</strong><small>查询覆盖度</small></div><div class="metric"><strong>${q.prediction.candidate_species_count}</strong><small>检出候选物种</small></div></div>
    ${q.flags.length?`<div class="review-prompt"><div><b>为什么需要复核？</b><div class="flags">${q.flags.map(f=>`<span>${esc(reasons[f]||f)}</span>`).join('')}</div></div><button type="button" class="text-button" data-write-review>记录复核</button></div>`:''}
    <div class="detail-block"><h3>判断依据</h3><div class="table-scroll"><table><thead><tr><th>方法</th><th>物种判断</th><th>支持分数 / 阈值</th></tr></thead><tbody>${Object.entries(q.methods).map(([k,a])=>`<tr><td>${esc(methods[k])}</td><td>${fishLabel(a.assigned_species, '待定')}</td><td>${a.support_score==null?'规则判定':`${a.support_score.toFixed(3)} / ${a.threshold.toFixed(2)}`}</td></tr>`).join('')}</tbody></table></div>${methodNote}</div>
    <div class="detail-block"><h3>候选证据</h3><div class="table-scroll"><table><thead><tr><th>物种</th><th>相似度</th><th>覆盖度</th><th>Bit score</th></tr></thead><tbody>${q.prediction.candidates.slice(0,5).map(c=>`<tr><td>${candidateLabel(c.species)}</td><td>${c.identity_percent.toFixed(3)}%</td><td>${percent(c.query_coverage_fraction)}</td><td>${c.bit_score}</td></tr>`).join('')||'<tr><td colspan="4">当前设置下无命中</td></tr>'}</tbody></table></div>${q.prediction.top_score_tied_species.length>1?`<p class="help">最高分并列：${q.prediction.top_score_tied_species.map(name=>fishLabel(name)).join('、')}。</p>`:''}</div>
    <div class="detail-block"><h3>当前参考组的区分位点</h3><p class="help">前两候选各自全部参考记录在 ${e.comparable_positions} 个查询位置可共同比较（${percent(e.comparable_fraction)}）；观察到 ${e.diagnostic_count} 个组间固定差异位置。</p>${e.sites.length?`<div class="table-scroll"><table><thead><tr><th>查询位置</th><th>查询碱基</th><th>首选组</th><th>次选组</th></tr></thead><tbody>${e.sites.slice(0,20).map(s=>`<tr><td>${s.position}</td><td>${esc(s.query)}</td><td>${esc(s.top)}</td><td>${esc(s.runner)}</td></tr>`).join('')}</tbody></table></div><p class="footnote">展示前 20 个位置；完整列表随证据包导出。</p>`:''}<p class="footnote">${esc(e.scope)}</p></div>
    <div class="detail-block"><h3>首选参考比对</h3>${alignment(top)||'<p class="help">无可展示的比对。</p>'}</div>
    <div class="detail-block"><h3>人工复核</h3><p class="help">记录证据判断，不会修改机器结果；后续补充意见作为新记录追加。</p><form class="review-form" id="review-form"><div><label for="reviewer">复核人</label><input id="reviewer" maxlength="60" autocomplete="name" required></div><div><label for="verdict">复核结论</label><select id="verdict"><option value="unresolved">证据不足，保留待定</option><option value="supported">证据支持当前候选</option><option value="rejected">不支持当前候选</option></select></div><div class="full"><label for="review-note">复核依据</label><textarea id="review-note" maxlength="2000" placeholder="记录使用了哪些证据、仍存在哪些疑问…" required></textarea></div><div class="full"><button class="primary" type="submit">保存复核记录</button></div></form><div class="review-history">${history.length?history.slice().reverse().map(r=>`<div class="review-entry"><strong>${esc(verdicts[r.verdict])}</strong><p>${esc(r.note)}</p><small>${esc(r.reviewer)} · ${esc(date(r.created_at))}</small></div>`).join(''):'<p class="footnote">还没有复核记录。</p>'}</div></div>`;
  watchFishImageErrors($('#detail'));
  organizeDetail(q);
}
function organizeDetail(query) {
  const root=$("#detail"),blocks=[...root.querySelectorAll(':scope > .detail-block')];
  const tabs=document.createElement('div');tabs.className='detail-tabs';tabs.setAttribute('role','tablist');tabs.setAttribute('aria-label','序列证据详情');
  const groups=[['evidence','候选证据',[blocks[1]]],['alignment','序列比对',[blocks[3]]],['methods','模型对照',[blocks[0]]],['review','人工复核',[blocks[4]]]];
  const fold=document.createElement('details');fold.className='evidence-fold';
  const summary=document.createElement('summary');summary.append('当前参考组的区分位点');
  const count=document.createElement('span');count.textContent=`${query.evidence.diagnostic_count} 个位置`;summary.append(count);fold.append(summary);
  blocks[2].querySelector('h3').remove();while(blocks[2].firstChild)fold.append(blocks[2].firstChild);blocks[2].remove();
  groups[0][2].push(fold);
  root.append(tabs);
  for(const [key,label,nodes] of groups){
    const button=document.createElement('button');button.type='button';button.className='detail-tab';button.id=`detail-tab-${key}`;button.dataset.detailTab=key;button.setAttribute('role','tab');button.setAttribute('aria-controls',`detail-panel-${key}`);button.textContent=key==='methods'&&Object.keys(query.methods).length===1?'判断规则':label;tabs.append(button);
    const panel=document.createElement('div');panel.className='detail-tabpanel';panel.id=`detail-panel-${key}`;panel.dataset.detailPanel=key;panel.setAttribute('role','tabpanel');panel.setAttribute('aria-labelledby',button.id);nodes.forEach(node=>panel.append(node));root.append(panel);
  }
  selectDetailTab(state.detailTab);
}
function selectDetailTab(key,focus=false) {
  state.detailTab=key;
  document.querySelectorAll('[data-detail-tab]').forEach(button=>{const active=button.dataset.detailTab===key;button.setAttribute('aria-selected',String(active));button.tabIndex=active?0:-1;if(active&&focus)button.focus();});
  document.querySelectorAll('[data-detail-panel]').forEach(panel=>panel.hidden=panel.dataset.detailPanel!==key);
}
function renderReference() {
  const r = state.reference;
  const limits = r.policy.policies.tie_guard.thresholds;
  const [shortest, longest] = r.policy.evaluated_query_length_bp;
  const margin = limits.species_margin_fraction
    ? `<li>前两名相对分差低于 ${percent(limits.species_margin_fraction)}。</li>` : '';
  $('#reference-content').innerHTML = `<div class="reference-grid">
    <section class="panel"><h3>${esc(r.title)}</h3>
      <div class="scope-numbers"><div><strong>${r.records.toLocaleString('zh-CN')}</strong><span>条序列</span></div><div><strong>${r.species.toLocaleString('zh-CN')}</strong><span>种鱼</span></div></div>
      <p><a href="https://doi.org/${encodeURI(r.doi)}" target="_blank" rel="noreferrer">${esc(r.dataset)}</a></p>
      <p class="footnote">${esc(r.id)} · ${esc(r.license)}<br>${esc(r.attribution)}</p>
      <a href="#analysis">用这套参考库识别鱼类</a>
    </section>
    <section class="panel"><h3>何时待确认</h3><ul class="reference-rules">
      <li>相似度低于 ${limits.identity_percent}% 或覆盖度低于 ${percent(limits.coverage_fraction,0)}。</li>
      <li>多种鱼最高分并列。</li>${margin}
      <li>序列超出 ${shortest}–${longest} bp，或模糊碱基超过 1%。</li>
    </ul></section>
  </div>`;
}

function renderModels() {
  const version = state.reference;
  const evaluation = version.expanded_validation?.held_out;
  const summary = evaluation ? `<section class="panel validation-overview"><h3>鱼种识别验证</h3>
    <p class="help">使用同一数据来源预留的 ${evaluation.known + evaluation.unknown} 条序列。</p>
    <div class="table-scroll"><table><thead><tr><th scope="col">样本</th><th scope="col">正确识别</th><th scope="col">待确认</th><th scope="col">错误识别</th></tr></thead>
      <tbody><tr><th scope="row">库内 · ${evaluation.known} 条</th><td>${evaluation.correct}</td><td>${evaluation.known - evaluation.correct - evaluation.wrong_known}</td><td>${evaluation.wrong_known}</td></tr>
      <tr><th scope="row">库外 · ${evaluation.unknown} 条</th><td>—</td><td>${evaluation.unknown - evaluation.false_unknown}</td><td>${evaluation.false_unknown}</td></tr></tbody></table></div>
  </section>` : '';
  const legacy = version.research || version;
  const comparisons = [[methods.blast, legacy.native_external_rule],
    ...Object.entries(legacy.models).map(([key, model]) => [methods[key], model.native_external])];
  const rows = comparisons.map(([name, counts]) => `<tr><th scope="row">${esc(name)}</th>
    <td>${counts.known_correct_assignments} / ${counts.known_queries}</td>
    <td>${counts.known_wrong_assignments}</td>
    <td>${counts.unknown_false_assignments} / ${counts.unknown_queries}</td></tr>`).join('');
  $('#model-content').innerHTML = `${summary}<section class="panel validation-overview"><h3>DNA 对比与短片段实验</h3>
    <p class="help">选择金枪鱼示例，改变窗口起点，比较保留和错过差异位点时的判读结果。</p>
    <a href="#comparison">试做短片段实验</a>
  </section><details class="panel validation-overview legacy-validation"><summary>66 种实验库对照</summary>
    <div class="table-scroll"><table><thead><tr><th scope="col">方法</th><th scope="col">库内正确</th><th scope="col">库内错误</th><th scope="col">库外误判</th></tr></thead><tbody>${rows}</tbody></table></div>
  </details>`;
}
function updateLibrary() {
  const reference = state.reference;
  const library = reference.available_libraries?.find(item => item.id === $('#reference-library').value) || reference;
  const options = Object.entries(library.methods);
  $('#method').innerHTML = options.map(([key,label])=>`<option value="${esc(key)}">${esc(label)}</option>`).join('');
  $('#method-settings').hidden = options.length < 2;
  $('#reference-species').textContent = `（${library.species.toLocaleString('zh-CN')} 种鱼类）`;
  $('#reference-version').textContent = `${library.species.toLocaleString('zh-CN')} 种 · ${library.records.toLocaleString('zh-CN')} 条参考`;
}
$('#reference-library').addEventListener('change', updateLibrary);
let inputMode = 'upload';
let uploadedText = '';
let uploadVersion = 0;
let submitting = false;

function inputFeedback(message, error = false) {
  const feedback = $('#input-feedback');
  feedback.textContent = message;
  feedback.classList.toggle('input-error', error);
  $('#fasta').setAttribute('aria-invalid', String(error && inputMode === 'paste'));
}

function activeInput() {
  return inputMode === 'upload' ? uploadedText : $('#fasta').value.trim();
}

function summarizeInput() {
  const sequence = activeInput();
  if (!sequence) {
    inputFeedback(inputMode === 'upload' ? '每次最多 100 条序列，文件最大 256 KB。' : '单条序列可以只粘贴碱基。多条序列请使用 FASTA 格式。');
    return;
  }
  const headers = sequence.match(/^\s*>/gm)?.length ?? 0;
  inputFeedback(headers ? `检测到 ${headers} 条 FASTA 序列，提交时将检查格式。` : '已输入序列，提交时将检查格式。');
}

async function readUpload(file) {
  const version = ++uploadVersion;
  uploadedText = '';
  $('#file-summary').textContent = '正在读取文件…';
  try {
    if (file.size > 256000) throw new Error('文件超过 256 KB，请拆分后再上传。');
    const contents = (await file.text()).trim();
    if (version !== uploadVersion) return;
    if (!contents.startsWith('>')) throw new Error('请上传以 “>序列名称” 开头的 FASTA 文件。也可以把单条 COI 序列粘贴到「粘贴序列」。');
    uploadedText = contents;
    $('#file-summary').textContent = file.name;
    if (inputMode === 'upload') summarizeInput();
  } catch (error) {
    if (version !== uploadVersion) return;
    $('#file-summary').textContent = '拖入 FASTA 文件';
    if (inputMode === 'upload') inputFeedback(error.message, true);
  }
}

async function submitRun(payload) {
  const job = await api('/api/runs', {method:'POST', body:JSON.stringify(payload)});
  location.hash = `#result/${job.id}`;
}

function setSubmitting(active, example = false) {
  submitting = active;
  $('#submit').disabled = active;
  $('#example').disabled = active;
  $('#submit').textContent = active && !example ? '正在提交…' : '识别鱼类';
  $('#example').classList.toggle('working', active && example);
  $('#example').setAttribute('aria-busy', String(active && example));
}

document.querySelectorAll('[data-input-mode]').forEach(button => button.addEventListener('click', () => {
  inputMode = button.dataset.inputMode;
  document.querySelectorAll('[data-input-mode]').forEach(choice => choice.setAttribute('aria-pressed', String(choice === button)));
  $('#upload-input').hidden = inputMode !== 'upload';
  $('#paste-input').hidden = inputMode !== 'paste';
  summarizeInput();
  if (inputMode === 'paste') $('#fasta').focus();
}));
$('#fasta').addEventListener('input', summarizeInput);
$('#pick-file').addEventListener('click', () => $('#file').click());
$('#file').addEventListener('change', event => {
  const [file] = event.target.files;
  if (file) readUpload(file);
  event.target.value = '';
});
const dropzone = $('#dropzone');
dropzone.addEventListener('dragover', event => {
  if (!event.dataTransfer.types.includes('Files')) return;
  event.preventDefault();
  dropzone.classList.add('drag-over');
});
dropzone.addEventListener('dragleave', event => {
  if (!dropzone.contains(event.relatedTarget)) dropzone.classList.remove('drag-over');
});
dropzone.addEventListener('drop', event => {
  event.preventDefault();
  dropzone.classList.remove('drag-over');
  const files = event.dataTransfer.files;
  if (files.length > 1) {
    inputFeedback('请一次选择一个 FASTA 文件。一个文件内可以包含多条序列。', true);
  } else if (files.length === 1) {
    readUpload(files[0]);
  }
});

$('#run-form').addEventListener('submit', async event => {
  event.preventDefault();
  if (submitting) return;
  const input = activeInput();
  if (!input) {
    inputFeedback(inputMode === 'upload' ? '请先选择一个 FASTA 文件。' : '请先粘贴一段鱼类 COI 序列。', true);
    $(inputMode === 'upload' ? '#pick-file' : '#fasta').focus();
    return;
  }
  let fasta = input;
  if (inputMode === 'paste' && !input.startsWith('>')) {
    const bases = input.replace(/\s/g, '');
    if (!/^[ACGTRYSWKMBDHVN]+$/i.test(bases)) {
      inputFeedback('单条序列只能包含 DNA 碱基字母。多条序列请在每条序列前添加 “>序列名称”。', true);
      return;
    }
    fasta = `>fish_sample\n${bases}`;
  }
  setSubmitting(true);
  try {
    await submitRun({title:$('#title').value.trim() || '鱼类 COI 识别', method:$('#method').value, fasta_text:fasta,
      reference_version:$('#reference-library').value || null});
  } catch (error) {
    inputFeedback(error.message, true);
  } finally {
    setSubmitting(false);
  }
});

$('#example').addEventListener('click', async () => {
  if (submitting) return;
  setSubmitting(true, true);
  const label = $('#example').lastChild;
  label.textContent = '正在启动示例…';
  try {
    const examples = await api('/api/examples');
    const fasta = examples.map(({id, source_label, sequence}) => `>${id} species=${source_label.replaceAll(' ', '_')}\n${sequence}`).join('\n');
    await submitRun({title:'鱼类识别 · 真实示例', method:'blast', fasta_text:fasta,
      reference_version:$('#reference-library').value || null});
  } catch (error) {
    notify(error.message, true);
  } finally {
    label.textContent = '用真实鱼类示例试跑';
    setSubmitting(false);
  }
});
$("#refresh").addEventListener("click",()=>loadJobs().catch(e=>notify(e.message,true)));
$("#results").addEventListener("click",async event=>{
  const query=event.target.closest('[data-query]');
  if(query){state.key=query.dataset.query;state.detailTab='evidence';renderQueries();renderDetail();}
  const tab=event.target.closest('[data-detail-tab]');if(tab)selectDetailTab(tab.dataset.detailTab);
  if(event.target.closest('[data-write-review]')) {
    selectDetailTab('review');
    $('#reviewer').focus();
  }
  if(event.target.closest('[data-review-filter]')) {
    $('#query-filter').value = state.filter === 'needs_review' ? 'all' : 'needs_review';
    $('#query-filter').dispatchEvent(new Event('change',{bubbles:true}));
  }
  if(event.target.closest('#replay')){event.target.disabled=true;try{const job=await api(`/api/runs/${state.job.id}/replay`,{method:'POST'});location.hash=`#result/${job.id}`;}catch(e){event.target.disabled=false;notify(e.message,true);}}
});
$("#results").addEventListener("input",event=>{if(event.target.id==='query-search'){state.search=event.target.value;renderQueries();}});
$("#results").addEventListener("change",event=>{if(event.target.id==='query-filter'){state.filter=event.target.value;renderQueries();}});
$("#results").addEventListener("submit",async event=>{
  if(event.target.id!=='review-form')return;event.preventDefault();const button=event.target.querySelector('button');button.disabled=true;
  const id=state.job.id,key=state.key;
  try{await api(`/api/runs/${id}/queries/${key}/reviews`,{method:'POST',body:JSON.stringify({reviewer:$("#reviewer").value,verdict:$("#verdict").value,note:$("#review-note").value})});
    const job=await api(`/api/runs/${id}`);if(state.job.id===id&&state.key===key){state.job=job;renderResults();}notify("复核记录已保存。");
  }catch(e){notify(e.message,true);}finally{button.disabled=false;}
});
window.addEventListener('hashchange',page);
$("#results").addEventListener('keydown',event=>{
  if(!event.target.matches('[data-detail-tab]')||!['ArrowLeft','ArrowRight','Home','End'].includes(event.key))return;
  event.preventDefault();const keys=['evidence','alignment','methods','review'];let index=keys.indexOf(state.detailTab);
  index=event.key==='Home'?0:event.key==='End'?keys.length-1:(index+(event.key==='ArrowRight'?1:-1)+keys.length)%keys.length;
  selectDetailTab(keys[index],true);
});
$("#collapse-nav").addEventListener('click',()=>{
  const collapsed=document.body.classList.toggle('nav-collapsed');$("#collapse-nav").setAttribute('aria-expanded',String(!collapsed));$("#collapse-nav").setAttribute('aria-label',collapsed?'展开侧栏':'收起侧栏');
  try{localStorage.setItem('coi-nav-collapsed',String(collapsed));}catch{}
});
try{if(localStorage.getItem('coi-nav-collapsed')==='true'){document.body.classList.add('nav-collapsed');$("#collapse-nav").setAttribute('aria-expanded','false');$("#collapse-nav").setAttribute('aria-label','展开侧栏');}}catch{}
async function tick(){
  try{if(!$('#history').hidden&&state.jobs.some(j=>['queued','running'].includes(j.status)))await loadJobs();
    if(location.hash===`#result/${state.job?.id}`&&['queued','running'].includes(state.job.status)){
      const id=state.job.id;const job=await api(`/api/runs/${id}`);
      if(location.hash===`#result/${id}`&&state.job.id===id&&(job.status!==state.job.status||job.stage!==state.job.stage)){
        state.job=job;if(job.result&&!state.key)state.key=job.result.queries[0]?.key;renderResults();
      }
    }}
  catch(e){notify(e.message,true);}finally{setTimeout(tick,1800);}
}
async function init(){page();try{state.reference=await api('/api/reference');const options=state.reference.available_libraries||[state.reference];$('#reference-library').innerHTML=options.map(library=>`<option value="${esc(library.id)}">${esc(library.title)}（${library.species.toLocaleString('zh-CN')} 种）</option>`).join('');$('#reference-library').disabled=false;updateLibrary();renderModels();renderReference();}catch(e){notify(e.message,true);}tick();}
init();
