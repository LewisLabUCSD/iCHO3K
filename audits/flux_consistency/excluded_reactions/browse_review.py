"""Build the offline, searchable reading view of the 127-row reaction review."""
import csv
from html import escape
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
GROUPS = {"glucloop_reactions": "Glucose", "tca_affecting_reactions": "TCA", "atp_loop_reactions": "ATP"}
OUTCOMES = {"Restores": "Abnormal net output", "Internal": "Closed-system circulation",
            "Can": "Active and passed", "Blocked": "Blocked alone"}
ASSAYS = {"sealed_ATPM": "ATP, sealed", "sealed_glucose": "Glucose, sealed",
          "C_free_glucose_export": "Glucose export, carbon-free", "C_free_ATPM": "ATP, carbon-free",
          "anoxic_glucose_ATPM": "ATP, no electron acceptor",
          "masked_inorganic_peroxide": "Peroxide, known routes closed",
          "linoleate_to_EPA": "Linoleate to EPA", "ALA_to_arachidonate": "ALA to arachidonate"}
HEAD = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>iCHO3K reaction exclusion review</title>
<style>
:root{font-family:"Source Sans 3",-apple-system,Arial,sans-serif;color:#172d36;background:#f6f8f7}body{max-width:1060px;margin:0 auto;padding:32px clamp(14px,4vw,48px) 60px}h1{font-size:clamp(1.7rem,4vw,2.65rem);margin:0 0 7px}p{line-height:1.5}a{color:#056859}nav,form,summary{display:flex;gap:14px;flex-wrap:wrap;align-items:center}form{margin:22px 0 8px}label{display:grid;gap:4px;font-size:.9rem}input,select{background:white;border:1px solid #889a9a;border-radius:4px;padding:8px;font:inherit}input{width:min(275px,72vw)}main{border-top:2px solid #375c59}details{border-bottom:1px solid #bdcecc;background:white}summary{display:list-item;cursor:pointer;padding:12px 14px}summary strong{font-family:monospace;font-size:1rem}summary span{color:#384d50;margin-left:14px}summary small{display:block;margin:3px 0 0 18px;color:#526764}article{padding:0 20px 12px;max-width:90ch}article p{margin:7px 0}code{overflow-wrap:anywhere}dt{font-weight:600}dd{margin:0 0 7px}table{border-collapse:collapse;margin:8px 0}td,th{text-align:left;padding:4px 13px 4px 0}tr+tr td{border-top:1px solid #dbe3df}[hidden]{display:none}
</style><header><h1>Section 2.1 reaction exclusions</h1><p>Biological evidence and in-memory add-backs in the omega-family-curated iCHO3K reconstruction. Flux values are model capacities in mmol/gDW/h. Growth is in h⁻¹.</p><nav><a href="README.md">Findings and methods</a><a href="reaction_review.tsv">Complete data table</a><a href="addback_pairs.tsv">Pair interactions</a></nav></header>
<form onsubmit="return false"><label>Reaction, gene or pathway<input id="query" type="search" placeholder="e.g. ICDHxm or aconitase"></label><label>Builder list<select id="group"><option value="">All lists</option><option>Glucose</option><option>TCA</option><option>ATP</option></select></label><label>Single add-back result<select id="outcome"><option value="">All outcomes</option><option>Abnormal net output</option><option>Closed-system circulation</option><option>Active and passed</option><option>Blocked alone</option></select></label><label>Biological review<select id="decision"><option value="">All decisions</option><option value="Prioritize">Prioritize for testing</option><option value="Prefer">Existing representation</option><option value="Revise">Revise the encoding</option><option value="Hold">Evidence needed</option></select></label></form>
<p id="count" aria-live="polite">127 reactions</p><main>"""
TAIL = """</main><script>
const fields = ['query','group','outcome','decision'].map(id=>document.getElementById(id));
const entries = Array.from(document.querySelectorAll('details'));
function filterRows(){
 const [query,group,outcome,decision]=fields.map(f=>f.value.trim()); let n=0;
 for(const e of entries){
  const ok=(!group||e.dataset.group===group)&&(!outcome||e.dataset.outcome===outcome)&&(!decision||e.dataset.decision===decision)&&(!query||e.textContent.toLowerCase().includes(query.toLowerCase()));
  e.hidden=!ok; if(ok)n++;
 }
 document.getElementById('count').textContent=n+' of '+entries.length+' reactions';
}
for(const f of fields) f.addEventListener('input',filterRows);
</script></html>"""


def encode(x):
    return escape(str(x), quote=True)


def card(r):
    group = GROUPS[r["builder_list"]]
    outcome = OUTCOMES[r["model_result_as_single_addback"].split()[0]]
    links = []
    for i, url in enumerate(re.findall(r"https?://[^\s|]+", r["evidence_urls"]), 1):
        links.append(f'<a href="{encode(url)}">Source {i}</a>')
    facts = [("Primary review decision", r["primary_review_decision"]), ("Biological assessment", r["biological_assessment"]), ("Rationale", r["biological_rationale"]),
             ("Recommended action", r["recommended_action"]), ("Evidence scope", r["evidence_scope"]),
             ("Gene rule", r["source_gene_symbols"] or "No source gene rule"),
             ("CHO RNA", r["RNA_support"] + (" · " + r["RNA_complete_GPR_positive_of_43"] + "/43 detected"
                         if r["RNA_complete_GPR_positive_of_43"] else "")),
             ("Admissible flux with all boundaries closed", r["sealed_single_min"] + " to " + r["sealed_single_max"]),
             ("Admissible flux with builder-open boundaries", r["open_single_min"] + " to " + r["open_single_max"])]
    if r["interacting_partners_in_exhaustive_pair_tests"]:
        facts.append(("Individually negative partners that recover an artifact", r["interacting_partners_in_exhaustive_pair_tests"]))
    facts = "".join(f"<dt>{encode(k)}</dt><dd>{encode(v)}</dd>" for k,v in facts)
    values = "".join(f"<tr><td>{v}</td><td>{encode(r[k])}</td></tr>" for k,v in ASSAYS.items())
    return (f'<details data-group="{group}" data-outcome="{outcome}" data-decision="{encode(r["primary_review_decision"].split()[0])}"><summary><strong>{encode(r["reaction_id"])}</strong>'
            f'<span>{encode(r["name"])}</span><small>{group} list · {outcome}</small></summary><article>'
            f'<p><code>{encode(r["source_equation"])}</code> &nbsp; [{encode(r["source_lower"])}, {encode(r["source_upper"])}]</p>'
            f'<dl>{facts}</dl><p>{" · ".join(links)}</p><table><thead><tr><th>Single-add-back challenge</th>'
            f'<th>Maximum</th></tr></thead><tbody>{values}</tbody></table></article></details>')


if __name__ == "__main__":
    with (HERE / "reaction_review.tsv").open() as f:
        cards = [card(row) for row in csv.DictReader(f, delimiter="\t")]
    assert len(cards) == 127
    (HERE / "reaction_review.html").write_text(HEAD + "\n".join(cards) + TAIL)
