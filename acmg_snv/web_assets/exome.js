"use strict";
const el = id => document.getElementById(id);
let token, offset = 0, version = 0;
const labels = {
  missense: "Faux-sens",
  primary: "Principale", secondary: "Secondaire", research: "Recherche",
  technical: "À vérifier", low: "B / LB",
  applied: "Retenu", not_met: "Non rempli", not_applied: "Écarté",
  not_evaluable: "Non évaluable", not_applicable: "Non applicable",
  supporting: "Soutien", moderate: "Modérée", strong: "Forte",
  very_strong: "Très forte", standalone: "Autonome",
};

function node(tag, value) {
  const item = document.createElement(tag);
  item.textContent = value ?? "—";
  return item;
}

async function request(path, data, headers = {}) {
  const response = await fetch("/exome/" + path, {
    method: "POST", credentials: "omit", headers,
    body: data instanceof File ? data : JSON.stringify({token, ...data})
  });
  const result = await response.json();
  if (!response.ok) throw new Error(result.error);
  return result;
}

function post(path, data) {
  return request(path, data, {"Content-Type": "application/json"});
}

function reportError(error) {
  el("status").textContent = error.message;
}

function fill(parent, values) {
  const row = document.createElement("tr");
  for (const value of values) row.append(node("td", value));
  parent.append(row);
  return row;
}

function classification(r) {
  if (r.status === "screening_only") return "Tri seul";
  const draft = r.provisional ? r.provisional + " provisoire" : "—";
  return [r.classification || draft,r.score ?? "—"].join(" · ");
}

function explain(r,body = el("body")) {
  const title = [r.gene,r.transcript,r.allele].filter(Boolean).join(" · ");
  body.append(node("h2", title), node("p",
    [r.effect,r.protein,r.disease,r.mode,r.origin]
      .filter(Boolean).join(" · ")));
  body.append(node("p", "ACMG " + classification(r) +
    " · Tri individuel " + r.priority + " · " + JSON.stringify(r.weights)));
  body.append(node("p", "GT " + (r.call.gt ?? "—") +
    " · DP " + (r.call.dp ?? "—") + " · GQ " + (r.call.gq ?? "—") +
    " · Fraction allélique " + (r.call.vaf?.toFixed(3) ?? "—")));
  population(body,r.observations.gnomad);
  if (r.frequency_note) body.append(node("p",r.frequency_note));
  if (r.review_reason) body.append(node("p",
    "Revue · " + r.review_reason + " · Aucun point ajouté."));
  if (r.observations.mechanism_note)
    body.append(node("p","Mécanisme · " + r.observations.mechanism_note));
  if (r.observations.window_note)
    body.append(node("p",r.observations.window_note + " · Hors score et tri."));
  missense(body,r);
  projection(body,r.annotation);
  if (r.observations.pvs1_review)
    body.append(node("p","PVS1 · " + r.observations.pvs1_review));
  if (r.hpo.length) body.append(node("p", "HPO · " + r.hpo.join(", ")));
  for (const message of [...r.quality,...r.alerts])
    body.append(node("p",message));
  if (r.region) body.append(node("p",r.region.reason));
  sources(body,r);
  criteria(body,r.criteria);
}

function sources(body,r) {
  const evidence = node("details","");
  evidence.append(node("summary","Sources et mesures locales"),
    node("p",JSON.stringify(r.observations)),
    node("p","Génotypes par source · " + JSON.stringify(r.call.callers || {})),
    node("p","Parents · " + JSON.stringify(r.parents)),
    node("p","REF vérifié · " + (r.reference_checked ? "oui" : "non")));
  if (r.literature.length) evidence.append(node("p",
    "Varaico · " + r.literature.map(link=>link.url).join(" ")));
  body.append(evidence);
}

function missense(body,r) {
  const obs = r.observations.missense;
  const alpha = r.annotation.alphamissense ?? r.observations.alpha;
  if (alpha != null) body.append(node("p","AlphaMissense " + alpha));
  if (r.annotation.cadd_phred != null)
    body.append(node("p","CADD PHRED " + r.annotation.cadd_phred));
  if (!obs) return;
  const lines = obs.features.map(f=>f.accession + " · " + f.kind + " " +
    f.start + "–" + f.end + " " + (f.note || ""));
  const x = obs.rmc;
  if (x.oe != null) lines.push("gnomAD RMC v2.1.1 · " + x.start + "–" +
    x.end + " · O/E " + x.oe + " · p " + x.p);
  if (r.missense_tie) lines.push("Départage uniquement · " +
    r.observations.missense_reason + " · +" + r.missense_tie);
  body.append(node("p",lines.join(" · ")));
}

function projection(body,ann) {
  const geo = ann.transcript_geometry || {};
  const fields = geo.computed_lof || {};
  const lines = [];
  if (geo.exon_number) lines.push("Exon " + geo.exon_number +
    "/" + geo.exon_count);
  if (geo.cds_stop_start) lines.push("Stop en CDS " + geo.cds_stop_start);
  const d = geo.last_junction_distance;
  if (d != null) lines.push("Dernière jonction " + Math.abs(d) +
    (d < 0 ? " nt avant" : " nt après") + " le début du stop");
  if (fields.nmd_region) lines.push("NMD · " + fields.nmd_region);
  if (fields.protein_fraction_lost != null) lines.push("Fraction tronquée " +
    (100*fields.protein_fraction_lost).toFixed(1) + " %");
  if (geo.exon_skip_prediction) lines.push("Saut hypothétique " +
    JSON.stringify(geo.exon_skip_prediction));
  if (ann.revel != null) lines.push("REVEL " + ann.revel +
    " (" + (ann.revel_source || "source non précisée") + ")");
  const starts = geo.downstream_in_frame_atg_residues;
  if (starts?.length) lines.push("Premier ATG en phase en aval · résidu " +
    starts[0] + " (activité à vérifier)");
  if (ann.spliceai != null) lines.push("SpliceAI " + ann.spliceai +
    " (" + (ann.spliceai_source || "source non précisée") + ")");
  if (ann.spliceai_donor_loss != null) lines.push("Perte du donneur " +
    ann.spliceai_donor_loss);
  if (lines.length) body.append(node("p",lines.join(" · ")));
}

function population(body,site) {
  if (!site) {
    body.append(node("p","Index gnomAD exomes · aucune mesure locale. " +
      "La rareté ne peut pas être déduite d’une absence."));
    return;
  }
  const lines = [site.source, "PASS"];
  if (site.an) lines.push("AC/AN " + site.ac + "/" + site.an);
  if (site.group_an) lines.push(site.group + " " +
    site.group_ac + "/" + site.group_an);
  if (site.faf_an) lines.push("FAF95 " + site.faf_group + " " +
    site.faf + " (AN " + site.faf_an + ")");
  body.append(node("p",lines.join(" · ")));
}

function publications(c) {
  const papers = (c.reviewed_publications || []).map(x =>
    "PMID " + x.pmid + (x.used ? " utilisé" : " à revoir"));
  const matches = (c.comparator_candidates || []).map(x =>
    "Comparateur à vérifier · " + x.allele + " " + x.classification +
    " · " + (x.check || "") + " " + x.url);
  return [...new Set([...papers,...matches])].join(" · ");
}

function criteria(body, rows) {
  const table = node("table","");
  const head = node("tr","");
  for (const name of ["Code","Évaluation","Force","Points","Justification"]) {
    head.append(node("th",name));
  }
  table.append(head);
  for (const c of rows) {
    const reason = [c.reason,c.lead && "Tri · " + c.lead,
      c.varaico && "Varaico · " + (c.varaico.observation_to_check || "signalé"),
      publications(c),c.review_inputs?.variables,c.source]
      .filter(Boolean).join(" · ");
    fill(table,[c.code,labels[c.status] || c.status,
      labels[c.strength] || c.strength,c.points,reason]);
  }
  body.append(table);
}

function pairReview(pairs) {
  if (!pairs.length) return;
  const more = node("details","");
  more.append(node("summary","Paires récessives à vérifier · " + pairs.length));
  more.append(node("p","Toutes les combinaisons admissibles, y compris " +
    "les alternatives au classement. Phase discordante = paire exclue. " +
    "Aucun point ACMG supplémentaire."));
  const table = node("table","");
  fill(table,["Gène et transcrit","Maladie","Allèles","Phase",
    "Indices individuels","Priorités A / B","Bonus de tri possible"]);
  for (const p of pairs) {
    fill(table,[p.gene + " · " + p.transcript,p.disease,
      p.allele + " + " + p.partner,p.phase,p.pair_support + "/2",
      p.priority_a + " / " + p.priority_b,p.bonus]);
  }
  more.append(table);
  el("body").append(more);
}

async function detail(r) {
  const data = await post("row",{id:r.id});
  el("body").replaceChildren();
  if (r.partner) el("body").append(node("p",
    "Paire candidate · phase " + r.phase + " · tri " + r.priority));
  pairReview(data.pairs);
  for (const v of data.variants) explain(v);
  if (data.others.length) {
    const more = node("details","");
    const scopes = new Set(data.variants.flatMap(
      v => v.observations.panel_review || []
    ));
    for (const scope of scopes)
      el("body").prepend(node("p","Indication à vérifier · " + scope));
    more.append(node("summary","Autres indications · " + data.others.length));
    el("body").append(more);
    for (const other of data.others) explain(other,more);
  }
  el("detail").showModal();
  el("detail").scrollTop = 0;
}

function renderRow(r) {
  const list = r.exploratory ? "Recherche · revue" : labels[r.category];
  const rank = r.boundary_tie
    ? r.rank + " (égalité " + r.tie_first + "–" + r.tie_last + ")"
    : r.rank;
  const tr = fill(el("rows"), [rank,list,r.gene || "—",
    [r.allele,r.partner].filter(Boolean).join(" + "),
    r.protein || r.effect || "—",r.gt,r.mode || "—",
    classification(r),
    r.priority,r.quality.join(" · ") || "—"]);
  const cell = node("td","");
  const button = node("button","Examiner");
  button.onclick = () => detail(r).catch(reportError);
  cell.append(button);
  tr.append(cell);
}

function filters() {
  const data = {offset};
  for (const id of ["category","sort","limit","query"]) data[id]=el(id).value;
  return data;
}

async function page(start) {
  const revision = ++version;
  offset = Math.max(0,start);
  const data = await post("page",filters());
  if (revision !== version) return;
  el("rows").replaceChildren();
  data.rows.forEach(renderRow);
  const end = offset + data.rows.length;
  el("count").textContent = data.total
    ? (offset+1) + "–" + end + " sur " + data.total : "Aucune hypothèse";
  el("previous").disabled = offset === 0;
  el("next").disabled = end >= data.total;
}

async function download(pairs=false) {
  const data = await post("page",
    {...filters(),export:true,export_pairs:pairs});
  const blob = new Blob(["\ufeff", data.tsv],
    {type:"text/tab-separated-values"});
  const link = document.createElement("a");
  link.href = URL.createObjectURL(blob);
  link.download = pairs ? "paires_ar.tsv" : "revue-exome.tsv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href),1000);
}

function counted(n,word) {
  return n + " " + word + (n > 1 ? "s" : "");
}

function showStats(s) {
  el("stats").textContent = [s.alternatives + " ALT dans le VCF",
    (s.quality_flags || 0) + " avec alerte qualité",
    (s.missing_gt || 0) + " génotypes manquants",
    s.public_index ? "ClinVar et HPO chargés" : "Index complémentaire absent",
    s.ontology ? "Similarité HPO active" : "Sans similarité HPO",
    s.alpha_index ? "AlphaMissense chargé" : "Sans index AlphaMissense",
    (s.gnomad.pending ? "v4.1.1 incomplète, v4.1 conservée · " : "") +
      (Object.keys(s.gnomad.files).length ? s.gnomad.release : "gnomAD") +
      " · " +
      Object.values(s.gnomad.files).filter(f=>!f.extract).length +
      "/24 chromosomes complets · " +
      counted(Object.values(s.gnomad.files).filter(f=>f.extract).length,
        "extrait") + " · " + counted(s.gnomad_hits || 0,"allèle"),
    s.spliceai ? "Index SpliceAI chargé" : "Sans index SpliceAI",
    (s.tied_outside || 0) + " hors Top 50 à égalité au seuil",
    s.missense_extra + " faux-sens hors Top 50",
    (s.exploratory || 0) + " pistes de recherche dans la revue",
    "Tri expérimental"].join(" · ");
}

async function analyze() {
  const settings = Object.fromEntries(new FormData(el("case")));
  const data = await request("run",el("file").files[0],{
    "Content-Type":"application/octet-stream",
    "X-Tandem-Options":encodeURIComponent(JSON.stringify(settings))
  });
  token = data.token;
  showStats(data.stats);
  el("query").value = "";
  el("category").value = "top";
  el("sort").value = "priority";
  await page(0);
  if (!el("rows").children.length) {
    el("category").value = "all";
    await page(0);
  }
  el("results").hidden = false;
  el("status").textContent = "Analyse terminée";
}

el("case").onsubmit = async event => {
  event.preventDefault();
  el("results").hidden = true;
  el("submit").disabled = true;
  el("status").textContent = "Analyse locale en cours…";
  try { await analyze(); }
  catch (error) { reportError(error); }
  finally { el("submit").disabled = false; }
};
for (const id of ["category","query","sort","limit"]) {
  el(id).oninput = () => page(0).catch(reportError);
}
el("next").onclick = () => page(offset+Number(el("limit").value))
  .catch(reportError);
el("previous").onclick = () => page(offset-Number(el("limit").value))
  .catch(reportError);
el("close").onclick = () => el("detail").close();
el("export").onclick = () => download().catch(reportError);
el("pairs").onclick = () => download(true).catch(reportError);
