'use strict';
(() => {
  const $ = id => document.getElementById(id);
  const {esc, number, locus, boxplot, depthRatio, tierBar, stackBars} = RiceCharts;
  const icons = {
    chat:'M20 14a4 4 0 0 1-4 4H9l-5 3V7a4 4 0 0 1 4-4h8a4 4 0 0 1 4 4ZM8 9h8M8 13h5',
    dna:'M4 3c0 10 16 8 16 18M20 3C20 13 4 11 4 21M6 6h12M9 9h6M6 18h12M9 15h6',
    grid:'M3 4h18v16H3zM3 10h18M3 15h18M10 10v10',
    report:'M9 5H6a2 2 0 0 0-2 2v12a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V7a2 2 0 0 0-2-2h-3M9 3h6v4H9zM8 14l3 3 5-6',
    up:'M12 20V4m-7 7 7-7 7 7', down:'m6 9 6 6 6-6', next:'m9 6 6 6-6 6', back:'m15 6-6 6 6 6',
    arrow:'M4 12h16m-6-6 6 6-6 6', diagonal:'M5 19 19 5M7 5h12v12',
    pulse:'M2 12h5l3-9 4 18 3-9h5', plus:'M12 4v16M4 12h16', close:'m6 6 12 12M6 18 18 6',
    compose:'M12 4H5a2 2 0 0 0-2 2v13a2 2 0 0 0 2 2h13a2 2 0 0 0 2-2v-7M9 15l1-4 9-9 3 3-9 9z',
    book:'M12 6Q8 3 2 4v15q6-1 10 2 4-3 10-2V4q-6-1-10 2v15',
    plot:'M3 3v18h18M9 4v3m-3 0h6v8H6zM6 11h6m-3 4v3M18 6v4m-3 0h6v6h-6zm3 6v2',
    search:'M18 10.5a7.5 7.5 0 1 1-15 0 7.5 7.5 0 0 1 15 0ZM16 16l5 5',
    layers:'m12 3 10 5-10 5L2 8zM2 12l10 5 10-5M2 16l10 5 10-5',
    compare:'M12 3v18M8 6H3v12h5M16 6h5v12h-5M6 10h2m8 4h2',
    upload:'M4 16v4h16v-4M12 16V3m-5 5 5-5 5 5',
    download:'M4 16v4h16v-4M12 3v12m-5-5 5 5 5-5',
    filter:'M3 5h18l-7 8v5l-4 2v-7Z',
    swap:'M3 8h18l-5-5M21 16H3l5 5', check:'m4 12 5 5L20 6',
    file:'M14 3H5v18h14V8zm0 0v5h5M9 12h6m-6 4h4',
    refresh:'M20 4v6h-6M4 20v-6h6M20 10a8 8 0 0 0-15-2M4 14a8 8 0 0 0 15 2',
    spark:'M10 3q1 8 8 9-7 1-8 9-1-8-8-9 7-1 8-9Zm9-1v6m-3-3h6',
    copy:'M8 8h12v13H8zM4 16H3V3h12v1', print:'M6 8V3h12v5M6 18H3V8h18v10h-3m-12-4h12v7H6zM17 11h1',
    info:'M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0ZM12 11v5m0-9v.5',
    code:'m7 7-5 5 5 5m10-10 5 5-5 5M14 4l-4 16'
  };
  const icon = name => `<svg class="icon icon-${name}" width="18" height="18" viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.8"><path d="${icons[name]}"/></svg>`;
  document.querySelectorAll('.architecture').forEach(el => el.append($('architecture').content.cloneNode(true)));
  document.querySelectorAll('[data-icon]').forEach(el => el.outerHTML = icon(el.dataset.icon));

  const enc = encodeURIComponent;
  const text = v => esc(v === 0 ? 0 : v || '—');
  const pct = n => n == null ? '—' : (n * 100).toFixed(1) + '%';
  const options = (pairs, active) => pairs.map(([k,v]) =>
    `<option value="${esc(k)}" ${k===active?'selected':''}>${esc(v)}</option>`).join('');
  const pill = (key, id, label, current) =>
    `<button type="button" data-${key}="${esc(id)}" aria-pressed="${current===id}">${esc(label)}</button>`;
  const pills = (key, items, active) => Object.entries(items).map(([k,v])=>pill(key,k,v,active)).join('');
  const badge = (t, tone=t) => `<span class="badge ${esc(tone)}">${esc(t)}</span>`;
  const jump = (attr,id,label) => `<button type="button" class="text" data-${attr}="${esc(id)}">${esc(label)}${icon('diagonal')}</button>`;
  const audit = (data,label='质控原始记录') =>
    `<details class="audit"><summary>${icon('code')}${esc(label)}</summary><pre>${esc(JSON.stringify(data,null,2))}</pre></details>`;
  function table(headers,rows,kind='') {
    if (!rows.length) return '<p class="no-results">暂无匹配记录</p>';
    return `<div class="scroll ${kind}"><table><thead><tr>${headers.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead>
      <tbody>${rows.map((r,i)=>`<tr${kind==='variants' ? ` data-row="${i}"` : ''}>${r.map(c=>`<td>${c}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
  }
  const calls = {E1:'直接分型', E2:'位点 / 标签', E3:'单倍型推断', E0:'未定型'};
  const sources = {bam:'BAM 实测',calls_tsv:'TSV 预调用',demo:'模拟演示',mock:'模拟演示',custom:'自定义 · 模拟定义'};
  const metrics = counts => `<div class="metrics">${Object.entries(calls).map(([t,v])=>
    `<div>${badge(t)} <small>${v}</small><strong>${number(counts[t] || 0)}</strong></div>`).join('')}</div>`;
  const source = r => sources[r.source_mode || (r.is_custom_input?'custom':'demo')];
  const sampleLink = s => jump('sample',s.sample_id,s.sample_id);
  const label = s => s.sample_id + ' · ' + (s.name || s.sample_id).split(' (')[0];
  const searchField = (id,hint) => `<label class="search">${icon('search')}<input type="search" id="${id}" placeholder="${hint}" aria-label="${hint}"></label>`;
  const smooth = () => matchMedia('(prefers-reduced-motion: reduce)').matches ? 'instant' : 'smooth';
  const reveal = el => el.scrollIntoView({block:'start',behavior:smooth()});
  const cache = new Map();
  function geneData(id,pop='All') {
    const url = `/api/genes/${enc(id)}?subpop=${enc(pop)}`;
    if (!cache.has(url)) cache.set(url,api(url).catch(e => {cache.delete(url); throw e;}));
    return cache.get(url);
  }
  let genes, accessions, parents, checks, summary, errorTimer;
  const revision = {};
  async function api(url, data, blob=false) {
    const response = await fetch(url, data===undefined ? {} : {
      method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(data)
    });
    if (!response.ok) throw Error((await response.json()).error || '请求失败');
    return blob ? response.blob() : response.json();
  }
  function error(e) {
    $('error').textContent=e.message;
    $('error').hidden=false;
    clearTimeout(errorTimer);
    errorTimer=setTimeout(()=>$('error').hidden=true,5500);
  }
  const run = fn => async e => { e?.preventDefault(); try { await fn(e); } catch (ex) { error(ex); } };
  function download(blob, name) {
    const link=document.createElement('a');
    link.download=name;
    link.href=URL.createObjectURL(blob);
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),30000);
  }
  function segmented(key, value) {
    document.querySelectorAll(`[data-${key}]`).forEach(b=>{
      const selected=b.dataset[key]===value;
      b.setAttribute('aria-pressed',selected);
      if (key!=='source') $(b.dataset[key]).hidden=!selected;
    });
  }
  function indicator() {
    const tab=document.querySelector('nav [aria-current]');
    if (!tab) return;
    $('indicator').style.width=tab.offsetWidth+'px';
    $('indicator').style.transform=`translateX(${tab.offsetLeft}px)`;
  }
  function route() {
    const tab=location.hash.slice(1);
    const id=['chat','genes','breed','reports'].includes(tab)?tab:'chat';
    document.querySelectorAll('main>section').forEach(s=>s.hidden=s.id!==id);
    document.querySelectorAll('nav a').forEach(a=>{
      if (a.hash==='#'+id) a.setAttribute('aria-current','page');
      else a.removeAttribute('aria-current');
    });
    indicator();
    $('settings').open=false;
    $('tip').hidden=true;
    if (id==='reports' && checks && !revision.report) run(()=>openReport())();
    window.scrollTo(0,0);
  }
  window.addEventListener('resize',indicator);
  new ResizeObserver(indicator).observe(document.querySelector('nav'));
  window.addEventListener('hashchange',route);

  // Curated events, literature effects and individual calls stay separate.
  const files = {bed:'BED',txt:'TXT',gene_index:'V2.1 基因索引',haplotypes:'单倍型',
    qtn_prior_table:'先验表',haplotype_effects:'文献效应',effect_sizes:'效应量',manifest:'校验清单'};
  const downloads = (n=8) => Object.entries(files).slice(0,n).map(([k,v])=>
    `<a class="action" href="/api/kb/download/${k}">${icon('download')}${v}</a>`).join('');
  const doi = value => (value||'').split(/;\s*/).map(id =>
    /^10\.\d{4,9}\/\S+$/i.test(id) ?
      `<a class="doi" target="_blank" rel="noopener noreferrer" href="https://doi.org/${esc(encodeURI(id))}">${esc(id)}${icon('diagonal')}</a>` : text(id)).join(' · ');
  const direction = {increase:'增加',decrease:'降低',neutral:'中性',unknown:'未知'};
  const judgment = {favourable:'有利',unfavourable:'不利',context_dependent:'依情境判断',neutral:'中性',unknown:'未知'};
  const effectBadges = (d,j) => `<div class="row effects">${badge('方向 · '+(direction[d]||d||'未报告'),'E2')}${badge('判断 · '+(judgment[j]||j||'未评定'),j==='favourable'?'E1':'')}</div>`;

  function definition(g,compact=false) {
    if (!g) return '<p class="note">本次 BED 发布未收录该基因的精确位点。</p>';
    const rows=g.sites.map((s,i)=>[`<button type="button" class="text" data-select="${i}">#${i+1}</button>`,
      badge(s.variant_class),`${esc(s.chrom)} [${number(s.bed_start)}, ${number(s.bed_end)})`,
      `<code>${esc(s.ref)} → ${esc(s.alt)}</code>`,number(s.ref_len)+' bp']);
    const haplotypes=!compact && g.haplotypes.length ?
      `<details><summary>多位点单倍型 · ${g.haplotypes.length}</summary>${
        table(['区块','标签','位置 · 1-based','状态'],g.haplotypes.map(h=>[esc(h.block_id),esc(h.label),esc(h.position),esc(h.hap_state)]))}</details>` : '';
    return `<div class="locus-card">${locus(g)}${table(['位点','类型','BED · 0-based','REF → ALT','REF 跨度'],rows,'variants')}${haplotypes}</div>`;
  }
  function syncSite(item,select=false) {
    const root=item.closest('.locus-card');
    const index=item.dataset.site ?? item.dataset.row ?? item.dataset.select;
    const row=root.querySelector(`[data-row="${index}"]`);
    const pin=root.querySelector(`[data-site="${index}"]`);
    const cls=select?'selected':'hovered';
    root.querySelectorAll('.'+cls).forEach(el=>el.classList.remove(cls));
    row.classList.add(cls);
    pin.classList.add(cls);
    root.querySelector(`[data-stem="${index}"]`).classList.add(cls);
    if (select) {
      root.querySelectorAll('[data-site]').forEach(el=>el.setAttribute('aria-pressed',el===pin));
      (item===pin ? row : pin).scrollIntoView({block:'nearest',inline:'nearest',behavior:smooth()});
    }
  }
  function evidence(g,compact=false) {
    const intro=`<div class="row"><h2>${esc(g.qtg)}</h2>${badge(g.evidence_tier)}
      <small>${esc(summary.tier_definitions[g.evidence_tier])}</small><span class="grow"></span>
      ${compact?jump('detail',g.gene_id,'完整证据'):`<button id="closeGene">${icon('back')}返回列表</button>`}</div>
      <p>${text(g.msu_id)}　${text(g.rap_id)} · ${text(g.traits)}</p>
      ${definition(g.curated,compact)}<p class="citations">DOI　${doi(g.source_doi)}</p>`;
    if (compact) return intro;
    return intro + `<div class="warning">${icon('info')}<div><b>Review_Gap</b>　${text(g.review_gap)}</div></div>
      <h3>单倍型效应 · ${g.haplotype_effect_count}</h3>
      <div class="effect-list">${g.haplotype_effects.map(h=>`<section class="effect">
        <div class="row"><strong>${text(h.trait)}</strong>${effectBadges(h.direction,h.judgment)}</div>
        <p>${text(h.effect)}</p><small>对照　${text(h.control_label)}</small>
        <p class="citations">DOI　${doi(h.doi)}</p>
        <details><summary>标记状态与情境</summary><pre>${text(h.marker_state)}</pre>
          <p>${text(h.context)}</p><small>${text(h.basis)} · ${text(h.locator)}</small></details>
      </section>`).join('')||'<p class="muted">暂无单倍型效应记录。</p>'}</div>
      ${audit(g.priors,`V2.1 先验 · ${g.prior_count} 条`)}
      ${audit(g.effect_sizes,`效应量记录 · ${g.effect_size_count} 条`)}
      <h3>下载数据与校验清单</h3><div class="row downloads">${downloads()}</div>`;
  }

  let tier='All', variant='All', timer, listY=0;
  function closeGene() {
    revision.card=Symbol();
    $('evidence').replaceChildren();
    $('browse').hidden=false;
    window.scrollTo(0,listY);
  }
  async function showGene(id) {
    const key=revision.card=Symbol();
    const detail=await api('/api/v21/gene/'+enc(id));
    if (key!==revision.card) return;
    listY=$('genes').hidden?0:window.scrollY;
    location.hash='genes';
    segmented('view','library');
    $('browse').hidden=true;
    $('evidence').innerHTML=`<article class="card">${evidence(detail)}</article>`;
    $('closeGene').onclick=closeGene;
    window.scrollTo(0,0);
  }
  async function search(offset=0) {
    clearTimeout(timer);
    const key=revision.search=Symbol();
    $('tiers').innerHTML=pills('tier',{All:'全部',T1:'T1',T2:'T2',T3:'T3',T4:'T4'},tier);
    $('vclass').innerHTML=pills('variant',{All:'全部',SNP:'SNP',InDel:'InDel',PAV:'PAV',Haplotype:'Haplotype'},variant);
    const params=new URLSearchParams({q:$('search').value,evidence_tier:tier,offset,limit:20,
      has_bam_bed:$('bed').checked?'exact_bed_only':'all',vclass:variant});
    const r=await api('/api/v21/search?'+params);
    if (revision.search!==key) return;
    $('resultCount').textContent='共 '+number(r.total)+' 个基因';
    const end=offset+r.results.length;
    $('results').innerHTML=table(['基因','MSU / RAP ID','文献层级','性状','BED 位点'],r.results.map(g=>[
      jump('detail',g.gene_id,g.qtg),text(g.msu_id)+`<small>${esc(g.rap_id)}</small>`,badge(g.evidence_tier),
      `<span class="clamp" title="${esc(g.traits)}">${text(g.traits)}</span>`,g.site_count||'—']),'gene-table')
      +`<div class="row pager"><button data-page="${offset-20}" ${offset?'':'disabled'}>${icon('back')}上一页</button>
      <small>${end?offset+1:0} – ${end} / ${number(r.total)}</small><button data-page="${end}" ${end>=r.total?'disabled':''}>下一页${icon('next')}</button></div>
      <details><summary>下载数据与校验清单</summary><div class="row downloads">${downloads()}</div></details>`;
  }
  $('search').oninput=()=>{
    revision.search=Symbol();
    clearTimeout(timer);
    timer=setTimeout(run(()=>search()),140);
  };
  $('bed').onchange=run(()=>search());

  let gene='GS3', trait='GL', pop='All', check='RN-P01', band=5, showBand=true;
  let definitions;
  function renderGenes() {
    $('genePills').innerHTML=genes.map(g=>{
      const t=definitions.get(g.gene_id).trait_distributions[g.primary_trait].trait;
      const variant=g.causal_variant_class.split(' (')[0].replace('Short ','');
      return `<button data-gene="${esc(g.gene_id)}" aria-pressed="${gene===g.gene_id}">
        <strong>${esc(g.gene_id)}</strong><span>${esc(t.name_zh)} ${badge(variant)}</span></button>`;
    }).join('');
  }
  async function plot() {
    const key=revision.plot=Symbol();
    const data=await geneData(gene,pop);
    if (revision.plot!==key) return;
    const dist=data.trait_distributions;
    if (!dist[trait]) trait=data.gene.primary_trait;
    const d=dist[trait], chosen=parents.find(p=>p.sample_id===check);
    const ref=chosen && Number.isFinite(chosen.phenotypes[trait]) ? {sample_id:check,value:chosen.phenotypes[trait]} : null;
    renderGenes();
    const traits=Object.fromEntries(Object.values(dist).map(x=>[x.trait.id,x.trait.name_zh]));
    const flow=[['E1','因果变异','G_direct'],['E2','位点 / 标签','G_chip'],['E3','单倍型','G_projected']];
    $('plot').innerHTML=`<article class="card">
      <div class="row"><h2>${esc(gene)} · ${esc(d.trait.name_zh)}分布</h2>
        ${badge('模拟 · '+data.total_accessions+' 份','')}<span class="grow"></span>
        <div class="row pills">${pills('trait',traits,trait)}</div>
        <div class="row pills">${pills('pop',{All:'全群体',Indica:'籼稻',Japonica:'粳稻',Aus:'Aus'},pop)}</div>
      </div>
      <div class="flow">${flow.map(([t,name,source])=>`<div>${badge(t)}<b>${name}</b><small>${source}</small><strong>${data.tier_counts[t]}</strong></div>`).join(icon('arrow'))}</div>
      ${tierBar(data.tier_counts)}
      <div class="row plot-controls">
        <label>对照品种<select id="check">${options([['','不显示'],...parents.map(p=>[p.sample_id,label(p)])],check)}</select></label>
        <label class="toggle"><input type="checkbox" id="showBand" ${showBand?'checked':''} ${ref?'':'disabled'}>对照区间</label>
        <label class="band">± <input aria-label="对照区间百分比" id="band" type="number" min="0" max="100" step="0.5" value="${band}" ${ref&&showBand?'':'disabled'}> %</label>
        <span class="grow"></span><small>${chosen&&!ref?'没有该性状的对照值':'选择散点查看材料体检'}</small>
      </div>
      ${boxplot(d,false,ref,showBand?band:0)}
      <h3>等位型分布</h3>${table(['Allele','材料数 / 频率','方向与育种判断','机制'],data.allele_summaries.map(a=>{
        const eff=a.trait_effects.find(t=>t.trait_id===trait);
        return [text(a.allele_id),a.count+' / '+pct(a.frequency),eff?effectBadges(eff.trait_direction,eff.breeding_value):'—',text(a.functional_note)];
      }))}</article>`;
    $('check').onchange=run(e=>{check=e.target.value;return plot();});
    $('showBand').onchange=run(e=>{showBand=e.target.checked;return plot();});
    $('band').onchange=run(e=>{band=Math.max(0,Math.min(100,+e.target.value));return plot();});
  }

  // Breeder tools use explicit sample IDs, including when panel and check names collide.
  const targets=[{gene:'GS3',allele:'GS3-A'},{gene:'GW5',allele:'GW5-Del1212'}];
  function renderTargets() {
    revision.stack=Symbol();
    $('stackResult').replaceChildren();
    $('targets').innerHTML=targets.map((t,i)=>{
      const choices=genes.filter(g=>g.gene_id===t.gene||!targets.some(x=>x.gene===g.gene_id));
      const alleles=Object.keys(genes.find(g=>g.gene_id===t.gene).allele_counts).filter(a=>a!=='unknown');
      if (!alleles.includes(t.allele)) t.allele=alleles[0];
      return `<div class="row target"><span class="index">${i+1}</span><select aria-label="目标基因 ${i+1}" data-target="${i}">${options(choices.map(g=>[g.gene_id,g.gene_id]),t.gene)}</select>
        <select aria-label="目标等位型 ${i+1}" data-allele="${i}">${options(alleles.map(a=>[a,a]),t.allele)}</select>
        <button type="button" data-remove="${i}" aria-label="删除目标" ${targets.length===1?'disabled':''}>${icon("close")}</button></div>`;
    }).join('');
    $('add').disabled=targets.length>=4;
  }
  $('add').onclick=()=>{
    targets.push({gene:genes.find(g=>!targets.some(t=>t.gene===g.gene_id)).gene_id});
    renderTargets();
  };
  $('stackForm').oninput=()=>{$('stackResult').replaceChildren();revision.stack=Symbol();};
  $('targets').onchange=e=>{
    const {target,allele}=e.target.dataset;
    if (target!=null) targets[target].gene=e.target.value;
    if (allele!=null) targets[allele].allele=e.target.value;
    renderTargets();
  };
  async function screenMaterials() {
    const key=revision.stack=Symbol();
    const r=await api('/api/breeder/stack',{targets,sample_ids:$('ids').value.trim()||null});
    if (revision.stack!==key) return;
    const frequency=f=>`${f.carrier_count} / ${f.called} · ${pct(f.frequency)}<small>总数 ${f.total}　E0 ${f.e0_count}</small>`;
    const details=items=>table(['材料','名称','亚群',...r.targets.map(t=>t.gene)],items.map(s=>
      [sampleLink(s),esc(s.name),esc(s.subpopulation),...s.calls.map(c=>badge(c.evidence_tier)+' '+text(c.allele))]));
    $('stackResult').innerHTML=`<article class="card"><h2>联合携带 ${r.joint.carrier_count} 份</h2>
      <p>模拟面板 · 入选 ${r.sample_count} 份，全部目标判齐 ${r.joint.called} 份。频率按携带材料数 / 可判定材料数计算。</p>
      ${r.unmatched_ids.length?`<p class="warning">未匹配编号　${esc(r.unmatched_ids.join('、'))}</p>`:''}
      ${stackBars([...r.per_gene,r.joint])}
      <details><summary>按亚群查看分母与频率</summary>${table(['目标型','全群体',...r.joint.subpopulations.map(s=>s.subpopulation)],[...r.per_gene,r.joint].map(f=>
        [esc(f.allele||'联合分型'),frequency(f),...f.subpopulations.map(frequency)]))}</details>
      <h3>完整联合携带 · ${r.carriers.length}</h3>${details(r.carriers)}
      <details><summary>E0 待补测 · ${r.unresolved.length}</summary>${details(r.unresolved)}</details></article>`;
  }
  $('stackForm').onsubmit=run(screenMaterials);
  function parentOptions() {
    const choices=[...parents.map(p=>['demo:'+p.sample_id,'模拟 · '+label(p)]),
      ...checks.map(p=>['checks:'+p.check_id,sources[p.source_mode]+' · '+label(p)+' · '+p.created_at])];
    for (const id of ['left','right']) $(id).innerHTML=options(choices,$(id).value||'demo:RN-P0'+(id==='left'?1:3));
  }
  const fetchReport=(mode,id)=>api((mode==='checks'?'/api/bam-checks/':'/api/report/')+enc(id));
  const callName=q=>q.evidence_tier==='E0'?'unknown':q.allele_id||q.gt||q.call_summary;
  function relation(a,b) {
    if (!b || a.evidence_tier==='E0' || b.evidence_tier==='E0') return badge('需补测 E0','E0');
    const value=q=>q.gt?q.gt.split(/[/|]/).sort().join('/'):callName(q);
    if (value(a)===value(b)) return badge('一致','E2');
    if ((a.breeding_value==='favourable')!==(b.breeding_value==='favourable')) {
      return badge('优势互补 · '+(a.breeding_value==='favourable'?'A':'B')+' 有利','E1');
    }
    return badge('分型不同','E3');
  }
  function comparison(a,b) {
    const same=a.is_synthetic===b.is_synthetic && a.kb_sha256===b.kb_sha256;
    const who=r=>label(r.sample)+' · '+source(r);
    if (!same) return `<p class="warning">来源或定义版本不同，仅并列展示各自分型，无法推断互补性。</p>
      <div class="columns">${[a,b].map(r=>`<div><h3>${esc(who(r))}</h3>${metrics(r.summary.tier_counts)}
        ${table(['基因 / 位点','分型'],r.qtns.map(q=>[text(q.gene_id)+`<small>${esc(q.variant_id)}</small>`,badge(q.evidence_tier)+' '+text(callName(q))]))}</div>`).join('')}</div>`;
    const key=q=>q.variant_id||q.gene_id;
    const other=new Map(b.qtns.map(q=>[key(q),q]));
    const rows=a.qtns.map(x=>{
      const y=other.get(key(x));
      return [text(x.gene_id)+`<small>${esc(x.variant_id||x.primary_trait_zh)}</small>`,badge(x.evidence_tier)+' '+text(callName(x)),
        y?badge(y.evidence_tier)+' '+text(callName(y)):'—',relation(x,y)];
    });
    return `<h2>双亲分型对照</h2><p>${a.is_synthetic?'优势互补指一方携带面板标注的有利型，另一方为其他已判定型。':'按同版定义比较已判定的分型。'}单凭分型差异无法预测后代增益。</p>`+
      table(['基因 / 位点','A · '+who(a),'B · '+who(b),'对照'],rows);
  }
  $('swap').onclick=()=>{
    const left=$('left'), right=$('right');
    [left.value,right.value]=[right.value,left.value];
    $('pair').requestSubmit();
  };
  $('pair').onchange=()=>{$('comparison').replaceChildren();revision.pair=Symbol();};
  $('pair').onsubmit=run(async()=>{
    const ids=[$('left').value,$('right').value];
    if (ids.includes('') || ids[0]===ids[1]) throw Error('请选择两份不同材料。');
    const key=revision.pair=Symbol();
    const reports=await Promise.all(ids.map(id=>fetchReport(...id.split(':'))));
    if (revision.pair===key) $('comparison').innerHTML=`<article class="card">${comparison(...reports)}</article>`;
  });
  const clearImport=()=>{$('parsed').replaceChildren();revision.parse=Symbol();};
  $('observations').oninput=()=>{
    clearImport();
    $('filename').textContent='使用下方编辑的观测表';
  };
  $('example').onclick=()=>{
    clearImport();
    $('filename').textContent='已载入示例 · 3 条观测';
    $('observations').value='编号\t性状\t基因\t染色体\t基因型\t表现型\t位点\t试验编号\nA01\t粒长\tGS3\tChr3\t1/1\t9.2\t\tS01\nA02\t产量\tDNR1\tChr1\t./.\tNA\t4058450\tS01\nA03\t粒宽\tGW5\tChr5\tNA\t2.8\t\tS01';
  };
  async function loadTable(file) {
    if (!file) return;
    clearImport();
    const key=revision.parse;
    const contents=await file.text();
    if (key!==revision.parse) return;
    $('observations').value=contents;
    $('filename').textContent=file.name;
  }
  $('file').onchange=run(e=>{
    const file=e.target.files[0];
    e.target.value='';
    return loadTable(file);
  });
  $('dropZone').ondragover=e=>{e.preventDefault();$('dropZone').classList.add('over');};
  $('dropZone').ondragleave=()=>$('dropZone').classList.remove('over');
  $('dropZone').ondrop=run(e=>{
    $('dropZone').classList.remove('over');
    return loadTable(e.dataTransfer.files[0]);
  });
  $('parse').onsubmit=run(async()=>{
    clearImport();
    const key=revision.parse;
    const r=await api('/api/breeder/parse-table',{text:$('observations').value});
    if (key!==revision.parse) return;
    const s=r.summary;
    $('parsed').innerHTML=`<article class="card"><div class="row"><h2>${s.sample_count} 份材料 · ${s.total_rows} 条观测</h2>
      <span class="grow"></span><button id="tsv">${icon("download")}导出标准化 TSV</button></div>
      <p>缺测 ${s.unknown_genotypes} 条，原值保留。观测表未提供分型质控，材料证据暂记 E0。</p>
      ${table(['编号 / 试验','性状 / 表现型','基因 / 位点','基因型','文献 / DOI','精确 BED'],r.rows.map(x=>[
        text(x.sample_id)+`<small>${esc(x.experiment_id)}</small>`,text(x.trait)+' / '+text(x.phenotype),
        (x.literature?jump('detail',x.literature.detail_id,x.gene):text(x.gene))+`<small>${esc(x.chrom)} ${esc(x.site)}</small>`,
        text(x.genotype)+`<small>${x.status==='unknown'?'unknown · E0':'待核 · E0'}</small>`,
        x.literature?badge(x.literature.evidence_tier)+`<small>${doi(x.literature.source_doi)}</small>`:'—',
        x.exact_bed?x.exact_bed.site_count+' 位点':'—']))}</article>`;
    $('tsv').onclick=()=>download(new Blob([r.standardized_tsv],{type:'text/tab-separated-values;charset=utf-8'}),'RiceNova_observations.tsv');
  });

  let report, mode='checks', filter='all', custom, toastTimer;
  const bamCommand = 'python3 cli.py bam-check --sample-id P01 --name Parent01 \\\n  --bam /srv/input/P01.bam --reference /srv/input/MSU7.fa \\\n  --state-dir private';
  async function copyCommand() {
    try {
      await navigator.clipboard.writeText(bamCommand);
    } catch {
      // On a plain HTTP LAN, the secure-context clipboard API may be unavailable.
      const range=document.createRange(), sel=window.getSelection();
      range.selectNodeContents($('bamCommand'));
      sel.removeAllRanges();
      sel.addRange(range);
      if (!document.execCommand('copy')) throw Error('浏览器未授权复制，命令已选中，请手动复制。');
      sel.removeAllRanges();
    }
    $('toast').innerHTML=icon('check')+'命令已复制';
    $('toast').hidden=false;
    clearTimeout(toastTimer);
    toastTimer=setTimeout(()=>$('toast').hidden=true,2300);
  }
  function emptyBam() {
    $('report').innerHTML=`<article class="card empty-state">
      <img src="assets/empty-bam.svg" width="228" height="128" alt="">
      <h2>暂无已检材料</h2>
      <p>在服务器的 RiceNova 目录运行以下命令，然后刷新列表。<br>请替换样本信息和文件路径，状态目录应与服务配置一致。</p>
      <div class="command">
        <div class="row"><span>Shell</span><span class="grow"></span><button id="copyCommand">${icon('copy')}复制命令</button></div>
        <pre id="bamCommand">${esc(bamCommand)}</pre>
      </div>
      <p>已检列表同时支持 TSV 预调用记录，来源单独标注。</p>
      <button class="text" id="tryDemo">查看模拟报告${icon('arrow')}</button>
    </article>`;
    $('copyCommand').onclick=run(copyCommand);
    $('tryDemo').onclick=run(()=>openReport('demo'));
  }

  function trace(q) {
    const steps=Array.isArray(q.tier_trace) ? q.tier_trace : Object.values(q.tier_trace);
    const rows=steps.map(t=>{
      const status=t.selected||t.passed?'采用':t.usage==='not_used'?'未采用':'未通过';
      const detail=t.site_id ? `${t.site_id} · ${t.gt} · DP ${t.dp??'—'} · GQ ${t.gq??'—'}` :
        t.signature || t.haplotype_id || (t.site_gts ? Object.values(t.site_gts).join(' · ') : q.call_summary);
      return `<div class="step">${badge(t.tier)} <b>${status}</b>
        <small>${text(detail)}</small><small>${esc(t.reason)}</small></div>`;
    });
    return `<details class="trace"><summary>${steps.map(t=>esc(t.tier)).join(icon('arrow'))} 分型依据</summary>
      ${rows.join('')}${audit(q)}</details>`;
  }
  function reportRows() {
    const items={all:'全部',alt:'变异 ALT',PAV:'PAV',Haplotype:'单倍型',E0:'E0 待补测'};
    $('filters').innerHTML=pills('filter',items,filter);
    const term=$('reportSearch').value.toLowerCase().trim();
    const rows=report.qtns.filter(q=>{
      if (![q.gene_id,q.msu_id,q.variant_id,...(q.aliases||[])].join(' ').toLowerCase().includes(term)) return false;
      if (filter==='alt') return q.is_alt ?? (q.evidence_tier==='E1' && q.tier_trace.E1.gt.includes('1'));
      if (filter==='E0') return q.evidence_tier==='E0';
      if (filter==='PAV') return q.variant_class==='PAV'||q.causal_site?.includes('PAV');
      if (filter==='Haplotype') return q.variant_class==='Haplotype'||q.evidence_tier==='E3';
      return true;
    });
    $('rowCount').textContent=rows.length+' / '+report.qtns.length+' 项';
    $('printScope').textContent=[items[filter],term,$('rowCount').textContent].filter(Boolean).join(' · ');
    $('reportRows').innerHTML=table(['基因','类型 / 位置','个体证据','分型','质控与依据'],rows.map(q=>[
      `<b>${text(q.gene_id)}</b><small>${esc(q.msu_id)}</small>`,
      q.variant_class?badge(q.variant_class)+`<small>${esc(q.chrom)}:${esc(q.pos)}</small>`:text(q.locus_used),
      badge(q.evidence_tier)+`<small>${esc(q.genotype_evidence)}</small>`,
      text(callName(q))+`<small>${esc(q.reason||q.primary_trait_zh)}</small>`,
      (q.variant_class==='PAV'?depthRatio(q):q.variant_class==='Haplotype'?text(q.call_summary):
        q.variant_class?`DP ${q.dp??'—'} · GQ ${q.gq??'—'}`:text(q.call_summary))+trace(q)]),'calls-table');
  }
  function displayReport(r) {
    report=r;
    filter='all';
    const s=r.sample;
    $('report').innerHTML=`<article class="card"><div class="row"><h2>${esc(label(s))}</h2>
      ${badge(source(r),r.source_mode==='bam'?'E1':r.source_mode==='calls_tsv'?'E2':'')}
      <small>${esc(s.subpopulation)} · ${esc(r.reference_genome)}</small></div>
      ${metrics(r.summary.tier_counts)}
      ${r.check_id?`<p>${esc(r.generated_at)} · 覆盖 ${r.summary.covered_genes} / ${r.summary.total_genes} 个基因 · 核验编号 ${esc(r.check_id)}</p>`:''}
      <div class="row report-filters"><div class="row pills" id="filters"></div><span class="grow"></span>
        ${searchField('reportSearch','搜索基因或位点')}<small id="rowCount" role="status"></small></div>
      <p id="printScope"></p><div id="reportRows"></div></article>`;
    $('reportSearch').oninput=reportRows;
    $('exports').innerHTML=['md','tsv','json'].map(f=>`<button data-export="${f}">${icon('download')}${f.toUpperCase()}</button>`).join('')+
      `<button id="print">${icon('print')}打印 PDF</button>`;
    $('print').onclick=()=>window.print();
    reportRows();
  }
  async function exportReport(fmt) {
    const r=report;
    const url=r.check_id?'/api/bam-checks/'+enc(r.check_id)+'/export':r.is_custom_input?'/api/report/custom':'/api/export/'+enc(r.sample.sample_id);
    const blob=await api(url+'?format='+fmt,r.is_custom_input?custom:undefined,true);
    download(blob,'RiceNova_'+r.sample.sample_id+'.'+fmt);
  }
  async function openReport(next=mode,id='') {
    const key=revision.report=Symbol();
    mode=next;
    segmented('source',mode);
    $('exports').replaceChildren();
    $('report').replaceChildren();
    $('custom').open=false;
    const entries=mode==='demo'?accessions.map(s=>[s.sample_id,label(s)]):checks.map(s=>[s.check_id,`${sources[s.source_mode]} · ${label(s)} · ${s.created_at}`]);
    $('sample').innerHTML=options(entries,id);
    $('sample').hidden=!entries.length;
    if (!entries.length) return emptyBam();
    if (id && $('sample').value!==id) throw Error('未找到指定材料。');
    const r=await fetchReport(mode,$('sample').value);
    if (revision.report===key) displayReport(r);
  }
  $('sample').onchange=run(()=>openReport(mode,$('sample').value));
  $('refresh').onclick=run(async()=>{
    checks=await api('/api/bam-checks');
    parentOptions();
    await openReport(mode,mode==='demo'?$('sample').value:'');
  });

  // Build actual site calls from the panel registry. No E tier is assigned client-side.
  function renderEditor() {
    $('callEditor').innerHTML=table(['基因','E1 因果变异','E2 位点','E3 单倍型','DP','GQ'],genes.map(({gene_id:id})=>{
      const {causal_variant:cv,locus_site:tag,haplotype:hap}=definitions.get(id).gene.tiers;
      const select=(tier,choices)=>`<select data-input="${id}" data-level="${tier}" aria-label="${id} ${tier}">
        ${options([['','未提供'],...choices],'')}</select>`;
      const choices=spec=>Object.entries(spec.gt_to_allele).map(([gt,a])=>[gt,gt+' · '+a]);
      const quality=k=>`<input aria-label="${id} ${k}" type="number" min="0" step="1" data-qc="${k}">`;
      return [`<b>${id}</b>`,select('E1',choices(cv)),select('E2',choices(tag)),
        select('E3',hap.haplotypes.map(h=>[h.signature,h.hap_id+' · '+h.signature+' · '+h.allele_id])),
        quality('DP'),quality('GQ')];
    }),'editor');
  }
  function visualCalls() {
    const calls={};
    for (const row of $('callEditor').querySelectorAll('tbody tr')) {
      const [cv,tag,hap]=row.querySelectorAll('select');
      if (!cv.value && !tag.value && !hap.value) continue;
      const id=cv.dataset.input;
      const tiers=definitions.get(id).gene.tiers;
      const [dp,gq]=[...row.querySelectorAll('input')].map(el=>el.valueAsNumber);
      if (![dp,gq].every(Number.isFinite)) throw Error(`请填写 ${id} 的 DP 和 GQ，或使用高级输入逐位点录入。`);
      const put=(spec,gt)=>{if (gt) calls[spec.site_id]={gt,dp,gq};};
      put(tiers.causal_variant,cv.value);
      put(tiers.locus_site,tag.value);
      if (hap.value) {
        tiers.haplotype.sites.forEach((site,i)=>{
          const allele=hap.value[i];
          if (![site.ref,site.alt].includes(allele)) throw Error('单倍型与面板定义不一致。');
          put(site,allele===site.ref?'0/0':'1/1');
        });
      }
    }
    return calls;
  }
  function parseCalls(value) {
    const input=value.trim();
    if (!input) throw Error('请填写位点，或收起高级输入使用上面的选项。');
    let result=Object.create(null);
    if (input.startsWith('{')) {
      try { result=JSON.parse(input); }
      catch { throw Error('请检查 JSON 的引号、逗号及括号。'); }
    } else {
      for (const line of input.split(/\n+/)) {
        const [sid,gt,dp,gq,...rest]=line.trim().split(/[\s,]+/);
        if (rest.length || !gt || ![+dp,+gq].every(Number.isFinite)) throw Error('每行需填写位点 ID、GT、DP 和 GQ。');
        if (sid in result) throw Error('位点重复录入 · '+sid);
        result[sid]={gt,dp:+dp,gq:+gq};
      }
    }
    const ids=new Set(genes.flatMap(g=>g.site_ids));
    for (const id of Object.keys(result)) if (!ids.has(id)) throw Error('模拟面板未定义该位点 · '+id);
    return result;
  }
  let advancedEdited=false;
  $('calls').oninput=()=>{advancedEdited=!!$('calls').value.trim();};
  $('advanced').ontoggle=()=>{
    const open=$('advanced').open;
    $('callEditor').querySelectorAll('input,select').forEach(el=>el.disabled=open);
    if (open && !advancedEdited) {
      $('calls').value='';
      try { $('calls').value=JSON.stringify(visualCalls(),null,2); }
      catch { /* Incomplete visual input can still be replaced in advanced mode. */ }
    }
  };
  $('sampleCalls').onclick=()=>{
    $('advanced').open=false;
    advancedEdited=false;
    $('calls').value='';
    const demo=[['E1','1/1'],['E1','0/0'],['E2','1/1'],['E3'],['E1','0/1'],[]];
    $('callEditor').querySelectorAll('tbody tr').forEach((row,i)=>{
      const [tier,gt]=demo[i] || [];
      row.querySelectorAll('select').forEach(el=>{
        el.value=el.dataset.level===tier?(gt||el.options[2].value):'';
      });
      row.querySelector('[data-qc=DP]').value=tier?24:'';
      row.querySelector('[data-qc=GQ]').value=tier?45:'';
    });
  };
  $('customForm').onsubmit=run(async()=>{
    const site_calls=$('advanced').open?parseCalls($('calls').value):visualCalls();
    if (!Object.keys(site_calls).length) throw Error('请至少录入一个位点，或载入演示数据。');
    const body={sample_id:$('customId').value,name:$('customName').value,site_calls};
    const key=revision.report=Symbol();
    const r=await api('/api/report/custom',body);
    if (key!==revision.report) return;
    custom=body;
    $('custom').open=false;
    segmented('source','customInput');
    $('sample').hidden=true;
    displayReport(r);
    reveal(document.querySelector('.report-tools'));
  });

  const demos=[
    ['book','文献证据','查询 DNR1 的\n证据与 BED 坐标','查一下 DNR1 的 V2.1 证据与 BED 坐标'],
    ['plot','表型分布','GS3 的粒长分布如何？','GS3 的粒长分布如何？'],
    ['report','亲本报告','查看 RN-P01 的亲本分型报告','查看 RN-P01 的亲本报告'],
    ['compare','双亲互补','RN-P01 和 RN-P03 有哪些互补位点？','比较 RN-P01 和 RN-P03 的互补位点'],
    ['filter','材料筛选','筛选同时携带 GS3 与 GW5 目标型的材料','筛选携带 GS3-A 和 GW5-Del1212 的材料']
  ];
  const settings=()=>({mode:$('mode').value,model:$('model').value,base_url:$('url').value});
  $('mode').onchange=()=>{
    resetPing();
    const local=$('mode').value==='local';
    $('engine').textContent=$('mode').selectedOptions[0].text;
    $('qwenFields').hidden=local;
    $('engineHint').textContent=local?'问题由本地知识库和分型面板回答。':'问题和事实包将发送到指定的 Qwen 服务。模型仅选择已核验的措辞，连接失败时使用本地回答。';
  };
  function resetPing() {
    revision.ping=Symbol();
    $('pingResult').textContent='';
    $('ping').disabled=false;
    $('settings').removeAttribute('data-status');
  }
  $('qwenFields').oninput=resetPing;
  $('ping').onclick=run(async()=>{
    const key=revision.ping=Symbol();
    const local=$('mode').value==='local';
    $('ping').disabled=true;
    $('pingResult').textContent='连接中…';
    const start=performance.now();
    try {
      const result=await (local?api('/api/health'):api('/api/llm/ping',settings()));
      if (revision.ping!==key) return;
      const ok=local?result.status==='ok':result.ok;
      $('settings').dataset.status=ok?'ok':'fail';
      $('pingResult').textContent=(local?'本地服务可用':result.message)+' · '+Math.round(performance.now()-start)+' ms';
    } catch (e) {
      if (revision.ping===key) {
        $('settings').dataset.status='fail';
        $('pingResult').textContent=e.message;
      }
    } finally { if (revision.ping===key) $('ping').disabled=false; }
  });
  function card({type,data:d},turn) {
    switch (type) {
      case 'v21_summary': return tierBar(d.tiers,'T')+table(['文献层级','含义','基因数'],Object.entries(d.tiers).map(([k,n])=>
        [badge(k),text(summary.tier_definitions[k]),n]));
      case 'v21_gene': return d.genes.map(g=>evidence(g,true)).join('<hr>');
      case 'curated_kb': return d.genes.map(g=>`<h2>${jump('detail',g.msu_id,g.qtg)} · MSU7</h2>${definition(g,true)}`).join('');
      case 'gene_chart': return `<h2>${d.gene_id} · ${d.distribution.trait.name_zh}（${d.distribution.trait.unit}）</h2>${boxplot(d.distribution,true,null,5,'turn-'+turn)}`;
      case 'parent_report': return `<h2>${esc(label(d.sample))} · ${source(d)}</h2>${metrics(d.summary.tier_counts)}
        ${jump(d.check_id?'check':'sample',d.check_id||d.sample.sample_id,'查看完整报告')}`;
      case 'parent_compare': return table(['基因',d.parent_a.sample_id,d.parent_b.sample_id,'对照'],
        d.rows.map(r=>[text(r.gene_id),badge(r.a_tier)+' '+text(r.a_allele),badge(r.b_tier)+' '+text(r.b_allele),relation({allele_id:r.a_allele,evidence_tier:r.a_tier,breeding_value:r.a_bv},
          {allele_id:r.b_allele,evidence_tier:r.b_tier,breeding_value:r.b_bv})]));
      case 'checked_comparison': return `<div class="columns">${d.parents.map(p=>
        `<div>${jump(p.check_id?'check':'sample',p.check_id||p.sample_id,label(p))} · ${esc(sources[p.source_mode]||'模拟')}${metrics(p.summary.tier_counts)}</div>`).join('')}</div>`+
        (d.differences.length?table(['基因','位点','亲本 A','亲本 B'],d.differences.map(r=>[esc(r.gene_id),esc(r.variant_id),esc(r.a_gt),esc(r.b_gt)])):'');
      case 'accession_screen': return table(['编号','名称','亚群','分型证据'],d.matches.map(s=>
        [sampleLink(s),text(s.name),text(s.subpopulation),s.calls.map(c=>badge(c.tier)+' '+text(c.allele_id)).join('　')]));
      default: throw Error('无法显示该卡片');
    }
  }

  let turn=0;
  function showExamples(show) {
    $('demos').hidden=!show;
    $('examples').setAttribute('aria-expanded',show);
  }
  $('examples').onclick=()=>{
    showExamples($('demos').hidden);
    if (!$('demos').hidden) reveal($('demos'));
  };
  $('newChat').onclick=()=>{
    revision.chat=Symbol();
    $('answer').replaceChildren();
    $('query').value='';
    $('send').disabled=false;
    $('chat').classList.remove('active');
    showExamples(true);
    $('query').focus({preventScroll:true});
    window.scrollTo({top:0,behavior:smooth()});
  };
  $('ask').onsubmit=run(async()=>{
    const query=$('query').value.trim().replace(/\s+/g,' ');
    if (!query || $('send').disabled) return;
    const key=revision.chat=Symbol();
    const id=++turn;
    $('query').value='';
    $('send').disabled=true;
    $('chat').classList.add('active');
    showExamples(false);
    const exchange=document.createElement('article');
    exchange.className='exchange';
    exchange.innerHTML=`<div class="question">${esc(query)}</div>
      <div class="response"><div class="byline"><img src="assets/logo.svg" width="30" height="30" alt="">RiceNova</div>
        <div class="reply"><p class="pending">正在查询…</p></div></div>`;
    $('answer').append(exchange);
    const reply=exchange.querySelector('.reply');
    reveal(exchange);
    try {
      const r=await api('/api/chat',{query,...settings()});
      if (revision.chat!==key) return;
      const engine=r.engine_used.startsWith('qwen:')?'Qwen':'本地引擎';
      exchange.querySelector('.byline').insertAdjacentHTML('beforeend',badge(engine,''));
      const caveat=r.card.type==='checked_comparison'?' 仅凭分型无法预测后代增益。':'';
      reply.innerHTML=`<p>${esc(r.reply+caveat)}</p>${r.warning?`<p class="warning">${esc(r.warning)}</p>`:''}
        <div class="card answer-card">${card(r.card,id)}</div>
        ${audit({intent:r.intent,facts:r.fact_pack},'证据溯源 (JSON)')}`;
    } catch (e) {
      if (revision.chat===key) reply.innerHTML=`<p class="warning">${icon('info')}${esc(e.message)}</p>`;
    } finally {
      if (revision.chat===key) {
        $('send').disabled=false;
        if (!$('chat').hidden) {
          const tall=exchange.offsetHeight+32>$('answer').clientHeight;
          reveal(tall?exchange.querySelector('.response'):exchange);
        }
      }
    }
  });
  $('query').onkeydown=e=>{
    if (e.key==='Enter'&&!e.shiftKey&&!e.isComposing) { e.preventDefault();$('ask').requestSubmit(); }
  };

  const handlers={
    demo:k=>{if (!$('send').disabled) { $('query').value=demos[k][3];$('ask').requestSubmit(); }},
    view:v=>segmented('view',v),
    work:v=>{
      segmented('work',v);
      if (v==='compare' && !revision.pair) $('pair').requestSubmit();
    },
    gene:k=>{gene=k;trait=null;return plot();},
    pop:k=>{pop=k;return plot();},
    trait:k=>{trait=k;return plot();},
    tier:k=>{tier=k;return search();},
    variant:k=>{variant=k;return search();},
    detail:showGene,
    page:async n=>{await search(+n);reveal($('results'));},
    remove:i=>{targets.splice(+i,1);renderTargets();},
    source:k=>openReport(k),
    sample:id=>{location.hash='reports';return openReport('demo',id);},
    check:async id=>{checks=await api('/api/bam-checks');parentOptions();location.hash='reports';return openReport('checks',id);},
    filter:k=>{filter=k;reportRows();},
    export:exportReport
  };
  document.addEventListener('click',async e=>{
    if (!$('settings').contains(e.target)) $('settings').open=false;
    $('tip').hidden=true;
    const item=e.target.closest('button,[data-sample],[data-site],[data-row]');
    if (!item) return;
    if (item.matches('[data-site],[data-row],[data-select]')) return syncSite(item,true);
    for (const [key,fn] of Object.entries(handlers)) {
      if (item.dataset[key]===undefined) continue;
      e.preventDefault();
      try { await fn(item.dataset[key]); } catch(ex) { error(ex); }
      return;
    }
  });
  function tooltip(e) {
    const el=e.target.closest('[data-tip]'), tip=$('tip');
    tip.hidden=!el;
    if (!el) return;
    const rect=el.getBoundingClientRect();
    const x=e.clientX??rect.right, y=e.clientY??rect.top;
    if (tip.textContent!==el.dataset.tip) tip.textContent=el.dataset.tip;
    const clamp=(v,size,max)=>Math.max(8,Math.min(v+size+24>max?v-size-14:v+14,max-size-8));
    tip.style.left=clamp(x,tip.offsetWidth,innerWidth)+'px';
    tip.style.top=clamp(y,tip.offsetHeight,innerHeight)+'px';
  }
  document.addEventListener('mousemove',tooltip);
  document.addEventListener('focusin',tooltip);
  for (const type of ['pointerover','focusin']) document.addEventListener(type,e=>{
    const item=e.target.closest('[data-site],[data-row]');
    if (item) syncSite(item);
  });
  for (const type of ['pointerout','focusout']) document.addEventListener(type,e=>{
    const root=e.target.closest('.locus-card');
    if (root) root.querySelectorAll('.hovered').forEach(el=>el.classList.remove('hovered'));
    $('tip').hidden=true;
  });
  document.addEventListener('scroll',()=>$('tip').hidden=true,true);
  document.addEventListener('keydown',e=>{
    if (e.key==='Escape') { $('settings').open=false;$('tip').hidden=true; }
    if (['Enter',' '].includes(e.key) && e.target.matches('svg [role="button"]')) {
      e.preventDefault();
      e.target.dispatchEvent(new MouseEvent('click',{bubbles:true}));
    }
  });
  run(async()=>{
    route();
    const [health,index,all,kb,history]=await Promise.all(['/api/health','/api/genes','/api/accessions','/api/v21/summary','/api/bam-checks'].map(url=>api(url)));
    genes=index.genes;
    accessions=all.accessions;
    parents=accessions.filter(s=>s.is_parent);
    checks=history;
    summary=kb;
    if (health.llm_url) $('url').value=health.llm_url;
    $('inventory').textContent=`${number(kb.genes)} QTG · ${health.kb_sites} BED`;
    $('scope').innerHTML=`<span>V2.1 文献库 <b>${number(kb.genes)}</b> 个基因</span><span><b>${health.kb_sites}</b> 个已核验位点</span><span><b>${all.total}</b> 份模拟材料</span>`;
    $('bedCount').textContent=`(${kb.bed_genes})`;
    $('demos').innerHTML=demos.map(([glyph,tag,title],i)=>`<button data-demo="${i}" title="${esc(demos[i][3])}">
      <span>${icon(glyph)}${tag}${icon('diagonal')}</span><b>${title}</b></button>`).join('');
    $('quickDownloads').innerHTML=downloads(3);
    const counts=kb.by_evidence_tier;
    $('kpis').innerHTML=`<div class="metrics">${Object.entries({QTG:kb.genes,...counts,BED:health.kb_sites}).map(([t,n])=>
      `<div><small>${t} · ${({QTG:'基因',BED:'精确位点',T1:'定义与效应',T2:'效应待核',T3:'自然变异',T4:'功能扰动'})[t]}</small><strong>${number(n)}</strong></div>`).join('')}</div>${tierBar(counts,'T')}`;
    segmented('view','library');
    segmented('work','stack');
    renderTargets();
    parentOptions();
    if (!$('reports').hidden && !revision.report) run(()=>openReport())();
    await Promise.all([search(),screenMaterials(),(async()=>{
      definitions=new Map(await Promise.all(genes.map(async g=>[g.gene_id,await geneData(g.gene_id)])));
      renderEditor();
      await plot();
    })()]);
  })();
})();
