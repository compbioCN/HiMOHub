// A static, self-contained snapshot of the visible evidence rows. No chat transcript.
const studies = {
  PsO: ['GSE314158', 'PXD021673', '10.1371/journal.pone.0240956', 7, 5, 5],
  UC: ['GSE283625', 'PMC6350310', '10.1186/s12014-019-9224-6', 8, 17, 15]
};
function valid(r) {
  const a = r?.spatial,
    b = r?.protein;
  if (!a || !b || !Object.hasOwn(studies, r.dx) || r.analysis !== 'program_panel_55') return false;
  const [geo, study, doi, n, nCase, nRef] = studies[r.dx];
  return /^[A-Z0-9.-]+$/.test(r.gene) && a.test === r.gene && a.project === geo && a.n === n && b.study === study && b.doi === doi && b.n_case === nCase && b.n_ref === nRef && Number.isInteger(b.row) && b.row > 0 && typeof b.passed === 'boolean' && (b.n_quantified === null ? r.dx === 'PsO' : Number.isInteger(b.n_quantified) && b.n_quantified > 0 && b.n_quantified <= nCase + nRef) && a.family_n === 67 && [a.q, a.p].every(p => Number.isFinite(p) && p >= 0 && p <= 1) && [b.fc, a.odds_ratio, a.odds_ratio_lo, a.odds_ratio_hi].every(x => Number.isFinite(x) && x > 0) && a.odds_ratio_lo <= a.odds_ratio && a.odds_ratio <= a.odds_ratio_hi && Array.isArray(a.reference_genes) && a.reference_genes.length > 0 && !a.reference_genes.includes(r.gene);
}
const safe = x => String(x).replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;').replaceAll('"', '&quot;').replaceAll("'", "&#39;");
const num = x => String(+x.toPrecision(4));
const style = '*{box-sizing:border-box}body{font:16px/1.55 Arial,sans-serif;color:#142847;max-width:970px;padding:0 20px;margin:24px auto;font-variant-numeric:tabular-nums}header{border-bottom:3px solid #125185;display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:4px}header strong{font-size:21px}h1{font-size:24px;line-height:1.2;margin:20px 0 10px}h2{font-size:18px;line-height:1.25;margin:0}p{margin:6px 0}.scope{font-weight:bold;color:#084a7e}ol{margin:15px 0;padding:0;list-style:none}li{border:1px solid #b3c9df;padding:12px 14px;margin-bottom:12px;break-inside:avoid}b{font-weight:700}.ok{color:#006853;font-weight:700}a{color:#064a86;text-decoration:underline}section{break-inside:avoid;margin:15px 0}span{display:inline-block}footer{border-top:2px solid #174775;padding:10px 0}small{display:block;font-size:14px;line-height:1.45}a,small,p{overflow-wrap:anywhere}@page{size:A4;margin:14mm}@media print{body{font-size:10pt;margin:0;padding:0;color:#000}h1{font-size:15pt}h2{font-size:12pt}small{font-size:9pt}li{padding:8pt;margin-bottom:7pt}a,.scope,.ok{color:#000}footer,h1,header{break-after:avoid}}';
export function report134(rows, total, filter, zh, overlap) {
  if (!rows.length || rows.length > 28 || !rows.every(valid) || !Number.isInteger(total) || total < rows.length || total > 28) throw Error('Incomplete selection');
  const t = (en, cn) => zh ? cn : en;
  const name = dx => dx === 'UC' ? t('UC colon', '溃疡性结肠炎结肠') : t('Psoriatic skin', '银屑病皮肤');
  const hit = v => v ? '<span class="ok">' + t('Pass', '通过') + '</span>' : t('Did not pass', '未通过');
  const sections = [...new Set(rows.map(r => r.dx))];
  const evidence = r => {
    const a = r.spatial,
      b = r.protein;
    const measured = b.n_quantified == null ? t('Individual protein coverage unavailable', '未报告该蛋白的实测人数') : t('Quantified in ', '实测 ') + b.n_quantified + '/' + (b.n_case + b.n_ref);
    return '<li><h2>' + safe(r.gene) + ' · ' + name(r.dx) + '</h2>' + '<p><b>' + t('Tissue protein', '组织蛋白') + '</b>　' + num(b.fc) + '× · ' + measured + ' · ' + hit(b.passed) + '　' + safe(b.sheet) + ' #' + b.row + '</p>' + '<p><b>' + t('Spatial RNA', '空间 RNA') + '</b>　OR ' + num(a.odds_ratio) + ' (95% CI ' + num(a.odds_ratio_lo) + '–' + num(a.odds_ratio_hi) + ') · P ' + num(a.p) + ' · BH q ' + num(a.q) + ' · ' + hit(a.q < .05) + '</p>' + '<small>' + safe(r.program_name) + ' · ' + t('Reference genes ', '参照基因 ') + safe(a.reference_genes.join(', ')) + '</small></li>';
  };
  const source = dx => {
    const [geo, study, doi, n, nCase, nRef] = studies[dx];
    const design = dx === 'UC' ? t('Untreated UC versus healthy mucosa. The UC workbook supplies the Significant UC_K flag. The spatial study examined colectomy specimens.', '未治疗 UC 与健康黏膜比较，沿用作者表中 Significant UC_K 标记。空间研究取材于结肠切除标本。') : t('Lesional versus healthy skin. The protein screen requires S2 inclusion, reported T < 0.05 and fold change ≥ 1.5 or ≤ 1/1.5. Protein data include imputation. Paired lesional and non-lesional spatial estimates were averaged per person.', '皮损与健康皮肤比较。蛋白筛选要求 S2 收录、报告 T < 0.05、倍数 ≥ 1.5 或 ≤ 1/1.5。原研究对蛋白数据有插补。空间分析按人平均皮损与非皮损估计。');
    return '<section><h2>' + name(dx) + '</h2><p>' + t('Spatial RNA', '空间 RNA') + ' · ' + n + t(' people', ' 人') + ' · <a rel="noreferrer noopener" href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + geo + '">' + geo + '</a><br>' + t('Protein cohort', '蛋白队列') + ' · ' + nCase + ' vs ' + nRef + ' · <a rel="noreferrer noopener" href="https://doi.org/' + doi + '">' + study + ' · ' + doi + '</a></p><small>' + safe(design) + '</small></section>';
  };
  const title = t('Tissue protein and spatial RNA', '组织蛋白与空间 RNA');
  const count = f => rows.filter(f).length;
  const summary = t('Protein screen ', '通过蛋白筛选 ') + count(r => r.protein.passed) + ' · ' + t('Spatial q < 0.05 ', '空间 q < 0.05 ') + count(r => r.spatial.q < .05) + ' · ' + t('Both ', '同时通过 ') + count(r => r.spatial.q < .05 && r.protein.passed);
  return '<!doctype html><html lang="' + (zh ? 'zh-CN' : 'en') + '"><head><meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\'; base-uri \'none\'; form-action \'none\'"><meta name="referrer" content="no-referrer"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HiMOHub · ' + title + '</title><style>' + style + '</style></head>' + '<body><header><strong>HiMOHub</strong>' + t('Extended panel', '扩展面板') + ' · ' + new Date().toISOString().slice(0, 10) + ' UTC</header><main><h1>' + title + '</h1>' + '<p class="scope">' + safe(filter) + ' · ' + rows.length + '/' + total + t(' selected records', ' 条所选记录') + (overlap ? ' · ' + t('Genes measured in both tissues', '两地均有记录的基因') : '') + '</p>' + '<p>' + safe(summary) + '</p><ol>' + rows.map(evidence).join('') + '</ol>' + sections.map(source).join('') + '<footer>' + safe(t('The two assays are matched by disease and organ in separate cohorts. Protein fold changes use healthy controls. Spatial OR > 1 indicates a higher relative RNA abundance in PanCK-high CD45-low cells than CD45-high PanCK-low cells. Each program excludes only the target from its reference. P values use the two-sided sign test, with BH adjustment for 67 tests per spatial study.', '两类检测来自不同队列，按疾病和器官匹配。蛋白倍数以健康组织为参照。空间 OR 大于 1 表示相对同程序参照基因，目标 RNA 在 PanCK 高、CD45 低细胞中的占比高于反向分组。每次仅剔除当前目标基因。P 值采用双侧符号检验，每项空间研究分别对 67 项检验进行 BH 校正。')) + (rows.some(r => r.overlaps_main126) ? '<p>' + t('The primary S100 analysis reuses these samples with both S100A8 and S100A9 excluded from the reference.', 'S100 主分析与本表共用样本，主分析从参照集中同时去掉 S100A8 和 S100A9。') + '</p>' : '') + '</footer></main></body></html>';
}
