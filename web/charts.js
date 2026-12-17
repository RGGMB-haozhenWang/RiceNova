/* Standalone SVG renderers. Data values and decisions come from the report APIs. */
'use strict';
const RiceCharts = (() => {
  const esc = value => String(value ?? '').replace(/[&<>"']/g,
    ch => ({'&':'&amp;', '<':'&lt;', '>':'&gt;', '"':'&quot;', "'":'&#39;'}[ch]));
  const number = value => Number(value).toLocaleString('en-US');
  const pValue = p => p < .001 ? p.toExponential(1).replace('e-', 'e−') : p.toFixed(3);
  const pct = f => f == null ? '—' : (100 * f).toFixed(1) + '%';
  const tierColors = {
    E1:'#0f766e', E2:'#478bc1', E3:'#c89b3c', E0:'#a5b3c5',
    T1:'#0f766e', T2:'#43ac9b', T3:'#d0aa59', T4:'#9baec4'
  };
  const classColors = {SNP:'#0f766e', InDel:'#2563eb', PAV:'#d97706'};
  const swatch = color => `<i class="swatch" style="background:${color}"></i>`;

  // Stable jitter keeps the same sample identifiable across repaints.
  function jitter(id) {
    let h = 2166136261;
    for (const c of id) h = Math.imul(h ^ c.charCodeAt(0), 16777619);
    h = Math.imul(h ^ (h >>> 16), 0x45d9f3b);
    return ((h ^ (h >>> 16)) >>> 0) / 4294967296 - .5;
  }

  function boxplot(distribution, compact = false, check = null, percent = 5, scope = 'panel') {
    const groups = distribution.groups.filter(g => g.stats.n);
    if (!groups.length) return '<p class="muted">该亚群暂无表型记录。</p>';
    const {unit, name_zh:name} = distribution.trait;
    const ck = Number.isFinite(check?.value);
    const W = compact ? 880 : 1060, H = compact ? 338 : 388;
    const left = 79, right = W - (ck ? 177 : 22), top = 55, bottom = H - 58;
    const step = (right - left) / groups.length;
    const center = check?.value, delta = ck ? Math.abs(center) * percent / 100 : 0;
    const bounds = ck ? [center - delta, center + delta] : [];
    const low = Math.min(...groups.map(g => g.stats.min), ...bounds);
    const high = Math.max(...groups.map(g => g.stats.max), ...bounds);
    const rough = (high - low || 1) / 5, order = 10 ** Math.floor(Math.log10(rough));
    const tick = [1, 1.5, 2, 2.5, 4, 5, 10].find(n => n * order >= rough) * order;
    const min = Math.floor(low / tick) * tick - (low === high ? tick : 0);
    const max = Math.ceil(high / tick) * tick + (low === high ? tick : 0);
    const y = v => bottom - (v - min) * (bottom - top) / (max - min);
    let defs = '', grid = '', marks = '', dots = '', parents = '', means = '';
    for (let i = 0; i <= Math.round((max - min) / tick); i++) {
      const v = min + i * tick, py = y(v);
      grid += `<path d="M${left} ${py}H${right}" stroke="#dbe5ed" stroke-dasharray="4 5"/>
        <path d="M${left} ${py}h-5" stroke="#8698a9"/>
        <text x="${left-11}" y="${py+4}" text-anchor="end">${+v.toFixed(3)}</text>`;
    }
    const band = ck ? `<g class="check-band">
      <title>${esc(check.sample_id)} · ${center} ${esc(unit)} ±${percent}%</title>
      <rect x="${left}" width="${right-left}" y="${y(bounds[1])}" height="${y(bounds[0])-y(bounds[1])}" fill="#e6bb5b" opacity=".15"/>
      <path d="M${left} ${y(center)}H${right+8}" stroke="#be8c2e" stroke-dasharray="7 4" stroke-width="1.65"/>
      <rect x="${right+8}" y="${y(center)-13}" width="166" height="26" rx="13" fill="#fff7e4" stroke="#ecd19d"/>
      <text x="${right+91}" y="${y(center)+4}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#895a10">CK: ${esc(check.sample_id)} · ${center}${percent ? ' ±'+percent+'%' : ''}</text>
    </g>` : '';

    groups.forEach((g, i) => {
      const {stats:s, vs_ref_welch:w, allele_id:id, is_reference:ref} = g;
      const unknown = id === 'unknown';
      const color = unknown ? '#8192a7' : ref ? '#4278ae' : id.endsWith('-Het') ? '#8970ac' : '#0f8877';
      const x = left + step * (i + .5), r = Math.min(47, step * .22);
      const label = unknown ? '未定型' : id;
      const summary = `${label} · n = ${s.n}\n中位数 ${s.median.toFixed(2)} · 均值 ${s.mean.toFixed(2)}\nQ1–Q3  ${s.q1.toFixed(2)}–${s.q3.toFixed(2)} ${unit}`;
      const grad = `iqr-${scope}-${i}`;
      defs += `<linearGradient id="${grad}" x2="0" y2="1">
        <stop stop-color="${color}" stop-opacity=".26"/><stop offset="1" stop-color="${color}" stop-opacity=".08"/>
      </linearGradient>`;
      const pillWidth = Math.min(175, step - 6);
      marks += `<g transform="translate(${x} 0)" text-anchor="middle" data-tip="${esc(summary)}" class="box-group">
        <rect x="${6-step/2}" width="${step-12}" height="${bottom}" rx="9" fill="${color}" class="group-bg" opacity="0"/>
        <g stroke="${color}" fill="none" stroke-width="1.7" class="iqr">
          <path d="M0 ${y(s.min)}V${y(s.q1)} M0 ${y(s.q3)}V${y(s.max)}
                   M${-r*.52} ${y(s.min)}h${r*1.04} M${-r*.52} ${y(s.max)}h${r*1.04}"/>
          <rect x="${-r}" y="${y(s.q3)}" width="${r*2}" height="${Math.max(1,y(s.q1)-y(s.q3))}" rx="4" fill="url(#${grad})"/>
          <path d="M${-r} ${y(s.median)}h${2*r}" stroke-width="3"/>
        </g>
        <text y="${bottom+24}" font-weight="650" fill="#1e3446" font-size="14">${esc(label)}</text>
        <text y="${bottom+44}">${ref ? 'REF · ' : unknown ? 'E0 · ' : ''}n = ${s.n}</text>
        ${w ? `<rect x="${-pillWidth/2}" y="9" width="${pillWidth}" height="26" rx="13" fill="${color}" fill-opacity=".09"/>
          <text y="26" font-size="12" fill="${color}" font-weight="600">Δ ${w.diff >= 0 ? '+' : ''}${w.diff.toFixed(2)} · p = ${pValue(w.p_value)}</text>` : ''}
      </g>`;
      for (const p of g.points) {
        const cx = x + jitter(p.sample_id) * r * 2.95;
        const tip = `${p.name} · ${p.sample_id}\n${label}　${p.evidence_tier}　${name} ${p.value} ${unit}\n点击查看材料体检`;
        const point = `<circle class="point" cx="${cx}" cy="${y(p.value)}" r="${p.is_parent ? 5.2 : 3.8}"
          fill="${p.is_parent ? '#fff' : color}" fill-opacity="${p.is_parent ? 1 : .68}"
          stroke="${p.is_parent ? color : '#fff'}" stroke-width="${p.is_parent ? 2.5 : .85}"
          data-tip="${esc(tip)}" role="button" tabindex="0" aria-label="${esc(tip)}" data-sample="${esc(p.sample_id)}"/>`;
        if (p.is_parent) parents += point;
        else dots += point;
      }
      means += `<path transform="translate(${x} ${y(s.mean)})" d="M0 -7L7 0 0 7 -7 0Z"
        fill="#153042" stroke="white" stroke-width="1.9" class="diamond" pointer-events="none"/>`;
    });
    return `<div class="plot-scroll"><svg class="plot" viewBox="0 0 ${W} ${H}" role="group" fill="#52667a"
      aria-label="${esc(name)}分布，单位 ${esc(unit)}，Welch 检验对照参考组">
      <defs>${defs}</defs>${grid}${band}
      <path d="M${left} ${top}V${bottom}H${right}" stroke="#73859a" stroke-width="1.3" fill="none"/>
      <text transform="translate(17 ${(top+bottom)/2}) rotate(-90)" text-anchor="middle" font-size="14" font-weight="600">${esc(name)} (${esc(unit)})</text>
      ${marks}${dots}${means}${parents}</svg></div>
      <div class="legend"><span><i class="legend-box"></i>四分位距 / 中位数</span><span><i class="mean"></i>均值</span>
      <span><i class="legend-ring"></i>命名亲本</span><span>Δ、p 相对 REF · 双侧 Welch 检验</span></div>`;
  }

  // Place labels in lanes. Only the label and head move, never the BED anchor.
  function layoutPins(sites, x) {
    const dense = sites.length > 9, gap = dense ? 28 : 126;
    const pins = sites.map((s,i) => ({s, i, anchor:(x(s.bed_start)+x(s.bed_end))/2}));
    const ordered = [...pins].sort((a,b) => a.anchor-b.anchor);
    const margin = 10 + gap/2, shift = dense ? 130 : 65;
    // Try the smallest row count first. Reserve room for neighbors on both
    // sides of each label before moving it away from the true coordinate.
    let rows = 1;
    for (; rows <= pins.length; rows++) {
      const fits = ordered.every((p,i) => {
        p.lane = i % rows;
        const previous = ordered[i-rows];
        const lower = Math.max(margin, p.anchor-shift, previous ? previous.head+gap : 0);
        let upper = Math.min(920-margin, p.anchor+shift);
        for (let j=i+rows; j<ordered.length; j+=rows) {
          upper = Math.min(upper, Math.min(920-margin,ordered[j].anchor+shift) - gap*(j-i)/rows);
        }
        p.head = Math.max(lower,Math.min(p.anchor,upper));
        return lower <= upper;
      });
      if (fits) break;
    }
    return {pins, dense, height:rows * (dense ? 27 : 38) + 27};
  }

  function locus(gene) {
    const {sites, core_rows:core = [], chrom} = gene;
    if (!sites.length) return '';
    const interval = core.find(r => r.chrom === chrom && r.region_type === 'gene_interval'
      && ['+','-'].includes(r.strand) && /^\d+-\d+$/.test(r.position));
    const model = interval?.position.split('-').map(Number);
    const minus = interval?.strand === '-';
    // The supplied model is 1-based inclusive. Draw the upstream window on its own strand.
    const a = model && model[0]-1, b = model && model[1];
    const promoter = model && (minus ? [b,b+2000] : [Math.max(a-2000,0),a]);
    const start = Math.min(...sites.map(s => s.bed_start), ...(model ? [a,...promoter] : []));
    const end = Math.max(...sites.map(s => s.bed_end), ...(model ? [b,...promoter] : []));
    const pad = Math.max(60, Math.round((end-start)*.07));
    const left = Math.max(0,start-pad), right = end+pad;
    const x = v => 54 + (v-left)*812/(right-left);
    const {pins,dense,height:y} = layoutPins(sites,x);
    const axisY = y + (model ? 57 : 23);
    let axis = '', body = '', stems = '', heads = '';
    for (let i=0; i<=4; i++) {
      const v = Math.round(left+i*(right-left)/4);
      axis += `<path d="M${x(v)} ${axisY}v6" stroke="#94a3b8"/>
        <text x="${x(v)}" y="${axisY+23}" text-anchor="middle">${number(v)}</text>`;
    }
    if (model) {
      const [p,q] = promoter.map(x);
      const startX = x(a), endX = x(b);
      const dir = minus ? -1 : 1;
      const tagX = Math.min(853,Math.max(67,(p+q)/2));
      const geneX = (startX+endX)/2;
      body = `<g><title>${esc(gene.qtg)} · [${a}, ${b}) · ${interval.strand}</title>
        <rect x="${p}" y="${y-8}" width="${q-p}" height="16" fill="#e0f5ec" rx="3"/>
        <path d="M${p} ${y}H${q}" stroke="#419787" stroke-width="2.8" stroke-dasharray="6 4"/>
        <rect x="${startX}" y="${y-8}" width="${endX-startX}" height="16" rx="3" fill="#147d73"/>
        <g text-anchor="middle" font-size="12" font-weight="600" fill="#12695f">
          <rect x="${tagX-55}" y="${y+20}" width="110" height="23" rx="11.5" fill="#e6f7f4"/>
          <text x="${tagX}" y="${y+36}">Promoter 2 kb</text>
          <text x="${geneX}" y="${y+36}">Gene body · ${minus ? '3′ ← 5′' : '5′ → 3′'}</text>
        </g></g>`;
      for (let u=startX+12; u<endX-8; u+=23) {
        body += `<path d="M${u} ${y-3.5}l${4*dir} 3.5 ${-4*dir} 3.5" fill="none" stroke="#dcfff6" stroke-width="1.6"/>`;
      }
    }
    for (const {s,i,anchor,head,lane} of pins) {
      const color = classColors[s.variant_class] || '#475569';
      const py = y-28-lane*(dense ? 27 : 38);
      const tip = `#${i+1}  ${s.variant_class} · ${chrom}:${s.pos} (1-based)\nBED [${s.bed_start}, ${s.bed_end}) · REF ${s.ref_len} bp`;
      const width = x(s.bed_end)-x(s.bed_start);
      stems += `<path data-stem="${i}" d="M${anchor} ${y}V${y-13}L${head} ${py+5}" stroke="${color}" stroke-width="${dense ? 1 : 1.6}" stroke-opacity="${dense ? .36 : .78}" fill="none"/>`;
      heads += `<g class="pin" tabindex="0" role="button" aria-label="${esc(tip)}" aria-pressed="false"
          data-site="${i}" data-tip="${esc(tip)}" fill="${color}">
        <rect class="span" x="${x(s.bed_start)}" y="${y-10}" width="${width}" height="20"/>
        <circle cx="${head}" cy="${py}" r="11" fill="transparent"/>
        <circle class="pin-head" cx="${head}" cy="${py}" r="${dense ? 10.5 : 5.8}" stroke="white" stroke-width="1.6"/>
        ${dense ? `<text x="${head}" y="${py+3.6}" text-anchor="middle" fill="white" font-size="10.5">${i+1}</text>` :
          `<text x="${head}" y="${py-12}" text-anchor="middle" font-size="12" font-weight="600">${s.variant_class} · ${number(s.bed_start)}</text>`}
      </g>`;
    }
    const classes = [...new Set(sites.map(s=>s.variant_class))];
    return `<div class="track-head"><span>MSU7 · ${esc(chrom)} · BED 0-based [start, end) · 独立缩放</span>
      <div class="legend">${classes.map(c=>`<span>${swatch(classColors[c])}${esc(c)}</span>`).join('')}</div></div>
      <div class="plot-scroll"><svg class="track" viewBox="0 0 920 ${axisY+34}" role="group" fill="#52667a"
        aria-label="${esc(gene.qtg)} MSU7 位点轨道">
        <path d="M54 ${y}H866" stroke="#c0d1d9" stroke-width="2"/>
        <path d="M54 ${axisY}H866" stroke="#cbd5e1"/>
        ${axis}${body}${stems}${heads}
      </svg></div><small>${model ? '' : '未提供基因边界，仅显示变异位置。'}选择位点可定位到下表。</small>`;
  }

  function tierBar(counts, mode = 'E') {
    const literature = mode === 'T' || 'T1' in counts;
    const tiers = literature ? ['T1','T2','T3','T4'] : ['E1','E2','E3','E0'];
    const total = tiers.reduce((n,t) => n+(counts[t] || 0),0);
    let end = 0;
    const slices = [], legend = [];
    for (const t of tiers) {
      const n = counts[t] || 0, width = total ? n/total*100 : 0;
      const label = `${t} · ${number(n)} · ${pct(total ? n/total : null)}`;
      slices.push(`<rect x="${end}%" width="${width}%" height="100%" fill="${tierColors[t]}" data-tip="${label}"><title>${label}</title></rect>`);
      end += width;
      legend.push(`<span>${swatch(tierColors[t])}${t} <b>${number(n)}</b> ${pct(total ? n/total : null)}</span>`);
    }
    return `<div class="tiers"><svg class="tier-bar" width="100%" height="12" role="img" aria-label="${literature?'文献分布':'分型覆盖'} · n = ${total}">${slices.join('')}</svg>
      <div class="legend">${legend.join('')}</div></div>`;
  }

  function depthRatio(pav) {
    const {body_mean_dp:body, flank_mean_dp:flank, depth_ratio:ratio} = pav;
    if (![body,flank,ratio].every(Number.isFinite) || flank<=0) {
      return `<small>${pav.anchor_dp==null ? '无可比深度' :
        '锚点 DP '+number(pav.anchor_dp)+' · 软剪切 '+pct(pav.softclip_frac)}</small>`;
    }
    // Marker positions scale with flank depth. A ratio alone cannot override the call's QC.
    const status = pav.evidence_tier !== 'E1' ? '待复核' :
      ({'1/1':'缺失', '0/0':'保留', '0/1':'杂合待复核'}[pav.gt] || '待复核');
    const scale = v => 160*v/Math.max(body,flank);
    const bars = [['靶区深度',body,'#0f766e'],['侧翼深度',flank,'#91a7bc']].map(([name,dp,c],i) =>
      `<g transform="translate(0 ${i*21})"><text y="14">${name}</text>
        <rect x="59" y="6" width="160" height="9" rx="4.5" fill="#edf2f6"/>
        <rect x="59" y="6" width="${scale(dp)}" height="9" rx="4.5" fill="${c}"/>
        <text x="270" y="14" text-anchor="end">${number(dp)}</text></g>`).join('');
    const marks = [.15,.70].map((t,i) => `<g transform="translate(${59+scale(t*flank)} 0)">
      <path d="M0 1V40" stroke="#805e25" stroke-dasharray="3 2"/>
      <text y="53" text-anchor="${i?'start':'end'}" fill="#8c651e">${t.toFixed(2)}</text></g>`).join('');
    return `<div class="depth-ratio"><b>${ratio.toFixed(2)}× · ${status}</b>
      <svg viewBox="0 0 272 57" fill="#475569" font-size="11.5" role="img" aria-label="靶区深度 ${body}，侧翼深度 ${flank}，比值 ${ratio}">${bars}${marks}</svg></div>`;
  }

  function stackBars(perGeneStats) {
    const rows = perGeneStats.map((s,i) => {
      const color = s.allele ? '#138779' : '#bc8e35';
      const label = `${s.allele || '联合携带'} · ${s.carrier_count} / ${s.called} · E0 ${s.e0_count}`;
      return `<g transform="translate(0 ${i*39})" data-tip="${esc(label)}">
        <text y="24" font-weight="600">${esc(s.allele || '联合携带')}</text>
        <rect x="150" y="12" width="480" height="15" rx="7.5" fill="#edf3f4"/>
        <rect x="150" y="12" width="${480*(s.frequency ?? 0)}" height="15" rx="7.5" fill="${color}"/>
        <text x="707" y="24" text-anchor="end" fill="${color}" font-weight="650">${pct(s.frequency)}</text>
        <text x="814" y="24" text-anchor="end">${s.carrier_count} / ${s.called}</text>
        <text x="918" y="24" text-anchor="end" fill="#64748b">E0  ${s.e0_count}</text></g>`;
    });
    return `<div class="plot-scroll"><svg class="stack-bars" role="img" fill="#334155" font-size="14" aria-label="目标型携带频率与判齐分母" viewBox="0 0 924 ${rows.length*39}">${rows.join('')}</svg></div>`;
  }
  return {boxplot, locus, tierBar, depthRatio, depthBar:depthRatio, stackBars, esc, number};
})();
