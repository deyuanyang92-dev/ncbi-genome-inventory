#!/usr/bin/env python3
"""Local web interface for genome_inventory.py (standard library only).

    python3 webapp.py                       # http://127.0.0.1:8765, results in ./genome_inventory_results
    python3 webapp.py --data-dir /mnt/p/genome_inventory --port 8800

The page runs the same command-line tool (so CLI and web always give identical results), shows the progress
log, renders the result tables with search/filter, and offers the Excel/TSV files for download.
Listens on 127.0.0.1 only; Host header, Origin and a per-launch token are checked (CSRF / DNS rebinding).
"""
import argparse
import json
import re
import secrets
import subprocess
import sys
import threading
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOL = HERE / "genome_inventory.py"
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 ._-]{0,80}$")
TABLES = ["assemblies", "species", "mitogenomes", "qc", "runs", "changes", "goat_pipeline"]
JOBS: "dict[str, subprocess.Popen]" = {}   # taxon -> running job
LOCK = threading.Lock()
TOKEN = secrets.token_urlsafe(24)      # per launch; the page sends it on every /api request
MAX_JOBS = 2
DL_TOOL = HERE / "genome_download.py"
# genome_download.py options the Download page may set: flag -> kind (bool | choice | int | text); anything else is rejected
DL_FLAGS = {
    "preset": ("choice", {"reference", "best", "chromosome", "annotated", "phylo", "mirror"}),
    "source": ("choice", {"refseq", "genbank", "all", "prefer-refseq", "prefer-genbank"}),
    "versions": ("choice", {"latest", "all"}),
    "layout": ("choice", {"flat", "by-assembly", "by-format"}),
    "rename": ("choice", {"accession", "species"}),
    "assembly-level": ("list", {"complete", "chromosome", "scaffold", "contig"}),
    "require-data": ("list", {"HiFi", "Hi-C", "RNA-seq", "ONT"}),
    "include": ("list", {"genome", "gff3", "gtf", "gbff", "rna", "cds", "protein", "seq-report"}),
    "mito": ("list", {"fasta", "gb"}),
    "exclude-atypical": ("bool",), "exclude-mag": ("bool",), "exclude-contaminated": ("bool",),
    "exclude-alternate": ("bool",), "best-per-species": ("bool",), "same-sample-mito": ("bool",), "gzip": ("bool",),
    "min-busco": ("num",), "min-contig-n50": ("num",), "max-per-species": ("num",), "max-per-genus": ("num",),
    "released-after": ("date",), "genus": ("text",), "species": ("text",),
}
TEXT_RE = re.compile(r"^[A-Za-z0-9 ,._-]{1,200}$")
DL_JOBS: "dict[tuple, subprocess.Popen]" = {}


def dl_args(args):
    """validated genome_download.py arguments from the page's {flag: value} dict (ValueError on anything unknown)"""
    out = []
    for k, v in args.items():
        spec = DL_FLAGS.get(k)
        if spec is None:
            raise ValueError(f"unknown option {k}")
        kind = spec[0]
        if kind == "bool":
            if v is True:
                out.append("--" + k)
            continue
        v = str(v)
        ok = {"choice": lambda: v in spec[1], "list": lambda: v and all(x in spec[1] for x in v.split(",")),
              "num": lambda: re.fullmatch(r"\d+(\.\d+)?", v), "date": lambda: re.fullmatch(r"\d{4}-\d{2}-\d{2}", v),
              "text": lambda: TEXT_RE.match(v)}[kind]()
        if not ok:
            raise ValueError(f"bad value for {k}")
        out += ["--" + k, v]
    return out

PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Genome Inventory</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#1d232b;--mute:#5f6b7a;--line:#dde2e8;--acc:#1f6feb;--accbg:#e8f0fe;--warn:#b54708;--ok:#067647;--bad:#b42318}
@media (prefers-color-scheme:dark){:root{--bg:#0f1318;--card:#171c22;--ink:#e6eaef;--mute:#9aa6b2;--line:#2a323c;--acc:#58a6ff;--accbg:#1b2a40;--warn:#f79009;--ok:#32d583;--bad:#f97066}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif;display:flex;min-height:100vh}
nav{width:210px;flex:none;background:var(--card);border-right:1px solid var(--line);padding:16px 10px;position:sticky;top:0;height:100vh;overflow:auto}
nav h1{font-size:16px;margin:0 6px 2px}nav .sub{margin:0 6px 14px;color:var(--mute);font-size:12px}
nav a{display:flex;gap:8px;align-items:center;padding:8px 10px;border-radius:7px;color:var(--ink);text-decoration:none;cursor:pointer;margin-bottom:2px}
nav a:hover{background:var(--bg)}nav a.on{background:var(--accbg);color:var(--acc);font-weight:600}
nav hr{border:0;border-top:1px solid var(--line);margin:10px 0}nav .cap{margin:4px 10px;color:var(--mute);font-size:11px;text-transform:uppercase;letter-spacing:.05em}
nav .res a{font-size:13px;padding:5px 10px}
main{flex:1;min-width:0;padding:20px 24px;max-width:1400px}
h2{margin:0 0 4px;font-size:20px}.lead{margin:0 0 16px;color:var(--mute)}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:14px;margin-bottom:14px}
.card h3{font-size:15px;margin:0 0 8px}.card p.hint{margin:0 0 8px;color:var(--mute);font-size:12.5px}
.feat{cursor:pointer}.feat:hover{border-color:var(--acc)}.feat .ico{font-size:22px}.feat ul{margin:6px 0 0;padding-left:18px;color:var(--mute);font-size:12.5px}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin-bottom:14px}
.tile{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}.tile b{display:block;font-size:24px}.tile span{color:var(--mute);font-size:12.5px}
.bars .b{display:flex;align-items:center;gap:8px;margin:3px 0;font-size:12.5px}.bars .b i{display:block;height:10px;background:var(--acc);border-radius:3px;min-width:2px}.bars .b span{width:120px;color:var(--mute);flex:none}
.row{display:flex;flex-wrap:wrap;gap:10px;align-items:center}
.opt{display:grid;grid-template-columns:130px 1fr;gap:6px 10px;align-items:center;margin-top:6px}.opt>label{color:var(--mute)}
label.chk{display:flex;gap:8px;align-items:flex-start;padding:3px 0;cursor:pointer}label.chk small{display:block;color:var(--mute)}
input[type=text],input[type=number],input[type=date],select{padding:6px 8px;border:1px solid var(--line);border-radius:6px;background:var(--bg);color:var(--ink);font:inherit;width:100%}
.row input[type=text]{min-width:220px;width:auto}
button{padding:7px 14px;border:0;border-radius:6px;background:var(--acc);color:#fff;cursor:pointer;font:inherit;font-weight:600}
button:disabled{opacity:.5;cursor:default}button.sec{background:transparent;color:var(--acc);border:1px solid var(--line)}
pre{max-height:240px;overflow:auto;background:var(--bg);padding:8px;border-radius:6px;margin:8px 0 0;font-size:12px;white-space:pre-wrap}
.tabs{display:flex;gap:6px;flex-wrap:wrap;margin:10px 0}.tabs button{background:transparent;color:var(--ink);border:1px solid var(--line);font-weight:500}
.tabs button.on{background:var(--acc);color:#fff;border-color:var(--acc)}
.tbl{overflow:auto;max-height:62vh;border:1px solid var(--line);border-radius:6px;margin-top:8px}
table{border-collapse:collapse;font-size:12px;white-space:nowrap}th,td{padding:4px 8px;border-bottom:1px solid var(--line);text-align:left}
th{position:sticky;top:0;background:var(--card);cursor:pointer}td.sub{color:var(--warn);font-weight:600}td.same{color:var(--ok)}
a{color:var(--acc)}.mute{color:var(--mute)}.cmd{font-family:ui-monospace,monospace;font-size:12px;background:var(--bg);padding:8px;border-radius:6px;word-break:break-all;margin-top:8px}
.msg.bad{color:var(--bad)}[hidden]{display:none!important}
.pill{display:inline-block;padding:2px 9px;border:1px solid var(--line);border-radius:99px;margin:2px;cursor:pointer;font-size:12.5px}.pill.on{background:var(--acc);color:#fff;border-color:var(--acc)}
@media(max-width:800px){body{display:block}nav{position:static;width:auto;height:auto}}
</style></head><body>
<nav><h1>Genome Inventory</h1><p class="sub">NCBI genomes, raw data, mitogenomes</p>
<a data-v="home">🏠 Overview</a><a data-v="inv">🔎 Inventory</a><a data-v="dl">⬇️ Download genomes</a><a data-v="res">📊 Results</a>
<hr><div class="cap">Inventories</div><div class="res" id="navres"><span class="mute" style="margin:0 10px;font-size:12px">none yet</span></div></nav>
<main>

<section id="v-home">
<h2>NCBI genome inventory</h2><p class="lead">Everything NCBI holds for a taxon, in one place: assemblies, raw reads, same-specimen mitogenomes and taxonomy. Pick a function.</p>
<div class="grid">
<div class="card feat" data-go="inv"><div class="ico">🔎</div><h3>Inventory a taxon</h3><p class="hint">Type a name or taxid, get Excel and TSV tables.</p>
<ul><li>assemblies with N50, level, release date</li><li>HiFi / Hi-C / RNA-seq / ONT runs linked to each assembly</li><li>same-specimen mitogenomes (substitutes flagged)</li><li>WoRMS taxonomy, QC and change tables</li><li>update mode: only new assemblies</li></ul></div>
<div class="card feat" data-go="res"><div class="ico">📊</div><h3>Browse results</h3><p class="hint">Dashboards and tables of every inventory run.</p>
<ul><li>counts: species, assemblies, chromosome level, with HiFi, with mitogenome</li><li>assembly level and sequencing technology charts</li><li>search, sort, key-column view of each table</li><li>download the Excel / TSV files</li></ul></div>
<div class="card feat" data-go="dl"><div class="ico">⬇️</div><h3>Download genomes</h3><p class="hint">Filter, preview, then download directly (no proxy).</p>
<ul><li>presets: reference, best, chromosome, annotated, phylo, mirror</li><li>filters: level, quality, release date, one per species</li><li>require HiFi / Hi-C data or a same-specimen mitogenome</li><li>formats: genome, gff3, gbff, protein ...</li><li>dry run shows what would be fetched</li></ul></div>
</div>
<div class="card"><h3>Command line</h3><p class="hint">The page runs the same tools, so CLI and web give identical results.</p>
<div class="cmd">python3 genome_inventory.py Annelida<br>python3 genome_download.py Siboglinidae --preset chromosome -n</div></div>
</section>

<section id="v-inv" hidden>
<h2>Inventory a taxon</h2><p class="lead">Runs <code>genome_inventory.py</code>; takes minutes for large taxa. Results appear under Inventories.</p>
<div class="grid">
<div class="card"><h3>Taxon</h3><div class="opt"><label>Name or taxid</label><input type="text" id="taxon" placeholder="e.g. Annelida"></div></div>
<div class="card"><h3>Scope</h3>
<label class="chk"><input type="checkbox" id="allv"><span>All assembly versions<small>default: latest only</small></span></label>
<label class="chk"><input type="checkbox" id="noworms"><span>Skip WoRMS taxonomy<small>faster; no marine-species check</small></span></label></div>
<div class="card"><h3>Refresh</h3>
<label class="chk"><input type="checkbox" id="update" checked><span>Update<small>fetch new assemblies only, keep earlier results</small></span></label>
<label class="chk"><input type="checkbox" id="refresh"><span>Full refresh<small>ignore cached results</small></span></label></div>
<div class="card"><h3>NCBI connection</h3><div class="opt"><label>Route</label><select id="iproxy"><option value="">direct (default)</option><option value="auto">auto (proxy fallback)</option><option value="env">env proxy</option></select></div></div>
</div>
<div class="row"><button id="run">Run inventory</button><span class="msg bad" id="runmsg"></span></div>
<pre id="log" hidden></pre>
</section>

<section id="v-dl" hidden>
<h2>Download genomes</h2><p class="lead">Choose filters, preview with a dry run, then download. Downloads go direct, never through the proxy. The data and mitogenome filters use the inventory chosen below.</p>
<div class="card" style="margin-bottom:14px"><div class="row">
<label>Inventory <select id="dltaxon" style="width:auto"></select></label>
<label>Preset <select id="dlpreset" style="width:auto"><option value="">(none)</option><option value="reference">reference</option><option value="best">best</option><option value="chromosome">chromosome</option><option value="annotated">annotated</option><option value="phylo">phylo</option><option value="mirror">mirror</option></select></label>
<span class="mute" id="presethint"></span></div></div>
<div class="grid">
<div class="card"><h3>Source and level</h3>
<div class="opt"><label>Source</label><select id="f-source"><option value="">default (prefer RefSeq)</option><option>refseq</option><option>genbank</option><option>all</option><option>prefer-refseq</option><option>prefer-genbank</option></select>
<label>Versions</label><select id="f-versions"><option value="">latest</option><option>all</option></select></div>
<p class="hint" style="margin-top:8px">Assembly level</p><div id="f-level"></div></div>
<div class="card"><h3>Quality</h3>
<label class="chk"><input type="checkbox" id="f-exclude-atypical"><span>Exclude atypical</span></label>
<label class="chk"><input type="checkbox" id="f-exclude-mag"><span>Exclude MAGs</span></label>
<label class="chk"><input type="checkbox" id="f-exclude-contaminated"><span>Exclude contaminated</span></label>
<label class="chk"><input type="checkbox" id="f-exclude-alternate"><span>Exclude alternate haplotypes</span></label>
<div class="opt"><label>Min BUSCO %</label><input type="number" id="f-min-busco" min="0" max="100"><label>Min contig N50</label><input type="number" id="f-min-contig-n50" min="0"><label>Released after</label><input type="date" id="f-released-after"></div></div>
<div class="card"><h3>Selection</h3>
<label class="chk"><input type="checkbox" id="f-best-per-species"><span>Best assembly per species</span></label>
<div class="opt"><label>Max per species</label><input type="number" id="f-max-per-species" min="1"><label>Max per genus</label><input type="number" id="f-max-per-genus" min="1"><label>Genus</label><input type="text" id="f-genus" placeholder="e.g. Paraescarpia"><label>Species</label><input type="text" id="f-species" placeholder="comma list"></div></div>
<div class="card"><h3>Linked data</h3><p class="hint">Uses the inventory above.</p><div id="f-req"></div>
<label class="chk"><input type="checkbox" id="f-same-sample-mito"><span>Has a same-specimen mitogenome</span></label>
<div class="opt"><label>Also fetch mito</label><select id="f-mito"><option value="">no</option><option value="fasta">fasta</option><option value="gb">gb</option><option value="fasta,gb">fasta + gb</option></select></div></div>
<div class="card"><h3>Files</h3><div id="f-inc"></div>
<label class="chk"><input type="checkbox" id="f-gzip"><span>Keep gzip</span></label>
<div class="opt"><label>Layout</label><select id="f-layout"><option value="">flat</option><option>by-assembly</option><option>by-format</option></select><label>File names</label><select id="f-rename"><option value="">accession</option><option>species</option></select></div></div>
<div class="card"><h3>Output</h3><div class="opt"><label>Folder name</label><input type="text" id="dlname" placeholder="genomes"></div><p class="hint" style="margin-top:8px">Saved inside the inventory folder.</p></div>
</div>
<div class="row"><button class="sec" id="dldry">Preview (dry run)</button><button id="dlrun">Download</button><span class="msg bad" id="dlmsg"></span></div>
<div class="cmd" id="dlcmd" hidden></div><div class="tiles" id="dlsum" style="margin-top:10px"></div><pre id="dllog" hidden></pre>
</section>

<section id="v-res" hidden>
<h2 id="vtitle">Results</h2><p class="lead" id="files"></p>
<div id="nores" class="card">No inventory yet. Run one under <a data-go="inv" style="cursor:pointer">Inventory</a>.</div>
<div id="resbody" hidden>
<div class="tiles" id="tiles"></div>
<div class="grid" id="charts"></div>
<div class="tabs" id="tabs"></div>
<div class="row"><input type="text" id="filter" placeholder="Filter rows (any column)"><span class="mute" id="count"></span>
<label><input type="checkbox" id="keycols" checked> key columns only</label></div>
<div class="tbl"><table id="tbl"></table></div></div>
</section>
</main>
<script>
const KEY={assemblies:["family","genus","species","Assembly Accession","Assembly Paired Assembly Accession","representative_derived","found_in_derived","assembly_content_derived","Assembly Level","assembly_type","Assembly Release Date","Assembly Submitter","Assembly Sequencing Tech","Assembly Stats Total Sequence Length","Assembly Stats Contig N50","Assembly Stats Scaffold N50","data_types_derived","link_evidence_derived","same_specimen_types_derived","other_specimen_types_derived","HiFi_runs","Hi-C_runs","RNA-seq_runs","ONT_runs","mito_accession","mito_length_bp","mito_source_derived","mito_note_derived"],
species:["class","order","family","species","organism_name","n_assemblies","assemblies","representative_assembly","rep_assembly_level","assembly_linked_types_derived","mito_accession","mito_source_derived","mito_note_derived","mito_from_assembly","goat_sequencing_status"],
mitogenomes:null,qc:null,changes:null,goat_pipeline:null,runs:["species_tax_id","Run","ScientificName","category_derived","category_confidence_derived","category_rule_derived","linked_assemblies_derived","specimen_derived","bases_Gb","BioProject","BioSample","Platform","Model","LibraryStrategy","experiment_title","library_protocol"]};
const TABS=["assemblies","species","mitogenomes","qc","runs","changes","goat_pipeline"];
let cur=null,tab="assemblies",data={},sortc=null,sortd=1,names=[];
const $=id=>document.getElementById(id),$$=s=>[...document.querySelectorAll(s)];
const TOKEN="__TOKEN__";
const esc=s=>String(s).replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
function auth(o){o=o||{};o.headers=Object.assign({},o.headers||{},{"X-Token":TOKEN});return o}
async function j(u,o){const r=await fetch(u,auth(o));if(!r.ok)throw new Error(await r.text());return r.json()}
const post=(u,b)=>j(u,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(b)});
function go(v){if(!$("v-"+v))v="home";$$("main>section").forEach(s=>s.hidden=s.id!="v-"+v);$$("nav>a").forEach(a=>a.classList.toggle("on",a.dataset.v==v));history.replaceState(null,"","#"+v);if(v=="dl")fillDl();if(v=="res"&&!cur&&names.length)openRes(names[0])}
$$("nav>a").forEach(a=>a.onclick=()=>go(a.dataset.v));document.addEventListener("click",e=>{const g=e.target.closest("[data-go]");if(g)go(g.dataset.go)});
async function listResults(){names=await j("/api/results");const n=$("navres");n.innerHTML=names.length?"":'<span class="mute" style="margin:0 10px;font-size:12px">none yet</span>';
 names.forEach(t=>{const a=document.createElement("a");a.textContent=t.replace(/_genome_inventory$/,"");a.title=t;a.onclick=()=>openRes(t);n.appendChild(a)})}
async function openRes(t){cur=t;data={};go("res");$("nores").hidden=true;$("resbody").hidden=false;$("vtitle").textContent=t;
 const f=await j("/api/files?taxon="+encodeURIComponent(t));
 $("files").innerHTML="Download: "+f.map(x=>'<a href="/files/'+encodeURIComponent(t)+'/'+encodeURIComponent(x)+'?token='+TOKEN+'">'+esc(x)+'</a>').join(" · ");
 $("tabs").innerHTML="";TABS.forEach(n=>{const b=document.createElement("button");b.textContent=n;b.onclick=()=>show(n);b.id="tab-"+n;$("tabs").appendChild(b)});
 await show("assemblies");dash()}
function parseTSV(s){const L=s.replace(/\r/g,"").split("\n").filter(x=>x.length);const h=L.shift().split("\t");return{h,rows:L.map(l=>l.split("\t"))}}
async function load(n){if(!data[n]){const r=await fetch("/api/table?taxon="+encodeURIComponent(cur)+"&name="+n,auth());data[n]=r.ok?parseTSV(await r.text()):{h:["(missing)"],rows:[]}}return data[n]}
async function show(n){tab=n;sortc=null;$$(".tabs button").forEach(b=>b.classList.toggle("on",b.id=="tab-"+n));await load(n);render()}
function render(){const d=data[tab];if(!d)return;let cols=d.h.map((c,i)=>i);
 if($("keycols").checked&&KEY[tab]){const k=KEY[tab].map(c=>d.h.indexOf(c)).filter(i=>i>=0);if(k.length)cols=k}
 const q=$("filter").value.toLowerCase();let rows=d.rows.filter(r=>!q||r.join("\t").toLowerCase().includes(q));
 if(sortc!==null)rows=rows.slice().sort((a,b)=>{const x=a[sortc]||"",y=b[sortc]||"";const nx=parseFloat(x),ny=parseFloat(y);return(!isNaN(nx)&&!isNaN(ny)?nx-ny:x.localeCompare(y))*sortd});
 $("count").textContent=rows.length+" / "+d.rows.length+" rows";
 let h="<thead><tr>"+cols.map(i=>'<th data-i="'+i+'">'+esc(d.h[i])+"</th>").join("")+"</tr></thead><tbody>";
 rows.slice(0,3000).forEach(r=>{h+="<tr>"+cols.map(i=>{const v=r[i]||"";const c=d.h[i]=="mito_source_derived"?(v.startsWith("SUBSTITUTE")?"sub":v?"same":""):"";return'<td class="'+c+'">'+esc(v.length>120?v.slice(0,120)+"…":v)+"</td>"}).join("")+"</tr>"});
 $("tbl").innerHTML=h+"</tbody>";$("tbl").querySelectorAll("th").forEach(th=>th.onclick=()=>{const i=+th.dataset.i;sortd=sortc===i?-sortd:1;sortc=i;render()})}
$("filter").oninput=render;$("keycols").onchange=render;
function count(d,col){const i=d.h.indexOf(col),m={};d.rows.forEach(r=>{const v=(i>=0&&r[i])||"(none)";m[v]=(m[v]||0)+1});return Object.entries(m).sort((a,b)=>b[1]-a[1])}
function bars(title,es){const mx=Math.max(1,...es.map(e=>e[1]));return'<div class="card bars"><h3>'+title+"</h3>"+es.slice(0,8).map(([k,v])=>'<div class="b"><span title="'+esc(k)+'">'+esc(k.slice(0,18))+'</span><i style="width:'+Math.round(v/mx*55)+'%"></i>'+v+"</div>").join("")+"</div>"}
async function dash(){const a=await load("assemblies"),s=await load("species"),m=await load("mitogenomes");
 const col=c=>a.h.indexOf(c),has=c=>a.rows.filter(r=>col(c)>=0&&r[col(c)]).length;
 const chrom=a.rows.filter(r=>/chromosome|complete/i.test(r[col("Assembly Level")]||"")).length;
 const ms=col("mito_source_derived"),sameMito=a.rows.filter(r=>ms>=0&&r[ms]&&!r[ms].startsWith("SUBSTITUTE")).length;
 const T=[[s.rows.length,"species"],[a.rows.length,"assemblies"],[chrom,"chromosome / complete"],[has("HiFi_runs"),"with HiFi"],[has("Hi-C_runs"),"with Hi-C"],[sameMito,"with same-specimen mito"],[m.rows.length,"mitogenome records"]];
 $("tiles").innerHTML=T.map(t=>'<div class="tile"><b>'+t[0]+"</b><span>"+t[1]+"</span></div>").join("");
 const rd=col("Assembly Release Date"),yrs={h:["y"],rows:a.rows.map(r=>[(r[rd]||"").slice(0,4)])};
 $("charts").innerHTML=bars("Assembly level",count(a,"Assembly Level"))+bars("Sequencing technology",count(a,"Assembly Sequencing Tech"))+bars("Families (assemblies)",count(a,"family"))+bars("Release year",count(yrs,"y").sort((x,y)=>y[0].localeCompare(x[0])))}
$("run").onclick=async()=>{const t=$("taxon").value.trim();if(!t)return;$("runmsg").textContent="";$("log").hidden=false;$("log").textContent="starting…";
 try{await post("/api/run",{taxon:t,no_worms:$("noworms").checked,all_versions:$("allv").checked,update:$("update").checked,refresh:$("refresh").checked,ncbi_proxy:$("iproxy").value})}
 catch(e){$("log").hidden=true;$("runmsg").textContent=e.message;return}poll(t)};
async function poll(t){const s=await j("/api/status?taxon="+encodeURIComponent(t));$("log").textContent=s.log;$("log").scrollTop=1e9;
 if(s.running)setTimeout(()=>poll(t),2000);else{await listResults();if(s.ok)openRes(s.taxon)}}
const LEVELS=["complete","chromosome","scaffold","contig"],REQ=["HiFi","Hi-C","RNA-seq","ONT"],INC=["genome","gff3","gtf","gbff","rna","cds","protein","seq-report"];
function pills(id,list,on){$(id).innerHTML=list.map(x=>'<span class="pill'+(on&&on.includes(x)?" on":"")+'" data-v="'+x+'">'+x+"</span>").join("");$(id).onclick=e=>{if(e.target.classList.contains("pill"))e.target.classList.toggle("on")}}
const PRESETS={reference:"RefSeq reference genomes",best:"best assembly per species",chromosome:"chromosome / complete level",annotated:"annotated assemblies",phylo:"one good assembly per species, for phylogenomics",mirror:"everything, files as on NCBI"};
pills("f-level",LEVELS);pills("f-req",REQ);pills("f-inc",INC,["genome"]);
$("dlpreset").onchange=()=>{$("presethint").textContent=PRESETS[$("dlpreset").value]||""};
function fillDl(){const s=$("dltaxon"),v=s.value;s.innerHTML=names.length?names.map(n=>'<option value="'+esc(n)+'">'+esc(n)+"</option>").join(""):'<option value="">(run an inventory first)</option>';if(v)s.value=v;else if(cur)s.value=cur}
const sel=id=>$$("#"+id+" .pill.on").map(p=>p.dataset.v);
function dlBody(dry){const g=id=>$(id).value.trim(),A={};
 const put=(k,v)=>{if(v!==""&&v!==false&&v!==undefined)A[k]=v};
 put("preset",g("dlpreset"));put("source",g("f-source"));put("versions",g("f-versions"));put("assembly-level",sel("f-level").join(","));
 ["exclude-atypical","exclude-mag","exclude-contaminated","exclude-alternate","best-per-species","same-sample-mito","gzip"].forEach(k=>put(k,$("f-"+k).checked));
 ["min-busco","min-contig-n50","released-after","max-per-species","max-per-genus","genus","species","mito","layout","rename"].forEach(k=>put(k,g("f-"+k)));
 put("require-data",sel("f-req").join(","));put("include",sel("f-inc").join(","));
 return{taxon:g("dltaxon"),name:g("dlname")||"genomes",args:A,dry_run:dry}}
async function dl(dry){$("dlmsg").textContent="";const b=dlBody(dry);if(!b.taxon){$("dlmsg").textContent="run an inventory first";return}
 $("dllog").hidden=false;$("dllog").textContent="starting…";$("dlsum").innerHTML="";
 try{const r=await post("/api/dl/run",b);$("dlcmd").hidden=false;$("dlcmd").textContent=r.cmd}catch(e){$("dllog").hidden=true;$("dlmsg").textContent=e.message;return}dlpoll(b.taxon,b.name)}
async function dlpoll(t,n){const s=await j("/api/dl/status?taxon="+encodeURIComponent(t)+"&name="+encodeURIComponent(n));$("dllog").textContent=s.log;$("dllog").scrollTop=1e9;
 $("dlsum").innerHTML=Object.entries(s.summary||{}).filter(([k,v])=>typeof v!="object").slice(0,8).map(([k,v])=>'<div class="tile"><b>'+esc(v)+"</b><span>"+esc(k)+"</span></div>").join("");
 if(s.running)setTimeout(()=>dlpoll(t,n),2000)}
$("dldry").onclick=()=>dl(true);$("dlrun").onclick=()=>dl(false);
listResults().then(()=>go(location.hash.slice(1)||"home"));
</script></body></html>"""


def safe_name(s):
    s = (s or "").strip()
    if not NAME_RE.match(s):
        raise ValueError("invalid taxon name")
    return s.replace(" ", "_")


class Handler(BaseHTTPRequestHandler):
    data_dir = Path("genome_inventory_results")
    port = 8765

    def host_ok(self):
        """DNS-rebinding guard: only our own loopback host names."""
        return self.headers.get("Host", "") in (f"127.0.0.1:{self.port}", f"localhost:{self.port}")

    def token_ok(self, q):
        """CSRF guard: other web pages cannot read the per-launch token from our page."""
        got = self.headers.get("X-Token") or q.get("token", "")
        return secrets.compare_digest(got, TOKEN)

    def log_message(self, fmt, *a):            # quiet
        pass

    def send(self, code, body, ctype="application/json; charset=utf-8", extra=None):
        b = body if isinstance(body, bytes) else body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(b)))
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(b)

    def result_dir(self, taxon):
        d = (self.data_dir / safe_name(taxon)).resolve()
        if self.data_dir.resolve() not in d.parents:
            raise ValueError("bad path")
        return d

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        q = dict(urllib.parse.parse_qsl(u.query))
        if not self.host_ok():
            return self.send(403, "forbidden host", "text/plain")
        try:
            if u.path == "/":
                return self.send(200, PAGE.replace("__TOKEN__", TOKEN), "text/html; charset=utf-8",
                                 {"Cache-Control": "no-store"})
            if not self.token_ok(q):
                return self.send(403, "missing or bad token", "text/plain")
            if u.path == "/api/results":
                names = sorted(p.name for p in self.data_dir.glob("*") if p.is_dir() and any(p.glob("*.xlsx")) or any(p.glob("*_assemblies.tsv")))
                return self.send(200, json.dumps(names))
            if u.path == "/api/files":
                d = self.result_dir(q.get("taxon"))
                return self.send(200, json.dumps(sorted(p.name for p in d.iterdir() if p.is_file()
                                                        and p.suffix in (".xlsx", ".tsv", ".log")
                                                        and not p.name.startswith(("~$", ".")))))  # Office lock files
            if u.path == "/api/table":
                name = q.get("name")
                if name not in TABLES:
                    raise ValueError("unknown table")
                d = self.result_dir(q.get("taxon"))
                hits = sorted(d.glob(f"*_{name}.tsv"))          # <Taxon>_<name>.tsv, folder name may differ
                f = hits[0] if hits else d / "missing"
                if not f.exists():
                    return self.send(404, "missing", "text/plain")
                return self.send(200, f.read_bytes(), "text/tab-separated-values; charset=utf-8")
            if u.path == "/api/status":
                taxon = safe_name(q.get("taxon"))
                d = self.result_dir(taxon)
                log = (d / "run.log").read_text(encoding="utf-8", errors="replace") if (d / "run.log").exists() else ""
                with LOCK:
                    p = JOBS.get(taxon)
                    running = p is not None and p.poll() is None
                    ok = p is not None and p.poll() == 0
                return self.send(200, json.dumps({"taxon": taxon, "running": running, "ok": ok,
                                                  "log": log[-20000:]}))
            if u.path == "/api/dl/status":
                d, out = self.dl_dir(q.get("taxon"), q.get("name"))
                lg = out / "run.log"
                log = lg.read_text(encoding="utf-8", errors="replace")[-20000:] if lg.exists() else ""
                try:
                    summary = json.loads((out / "run_summary.json").read_text())
                except (OSError, ValueError):
                    summary = {}
                with LOCK:
                    p = DL_JOBS.get((q.get("taxon"), out.name))
                    running = p is not None and p.poll() is None
                return self.send(200, json.dumps({"running": running, "log": log, "summary": summary}))
            if u.path.startswith("/files/"):
                parts = [urllib.parse.unquote(x) for x in u.path.split("/")[2:]]
                if len(parts) != 2 or "/" in parts[1] or parts[1].startswith("."):
                    raise ValueError("bad path")
                f = self.result_dir(parts[0]) / parts[1]
                if not f.is_file():
                    return self.send(404, "missing", "text/plain")
                ctype = ("application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                         if f.suffix == ".xlsx" else "text/plain; charset=utf-8")
                return self.send(200, f.read_bytes(), ctype,
                                 {"Content-Disposition": f'attachment; filename="{f.name}"'})
            return self.send(404, "not found", "text/plain")
        except ValueError as e:
            return self.send(400, str(e), "text/plain")

    def dl_dir(self, taxon, name):
        d = self.result_dir(taxon)
        if not NAME_RE.match(name or "") or name.startswith("."):
            raise ValueError("invalid folder name")
        return d, d / name.replace(" ", "_")

    def dl_run(self, taxon, body):
        """start genome_download.py on the chosen inventory's assemblies table (dry run or real download)"""
        try:
            d, out = self.dl_dir(taxon, body.get("name") or "genomes")
            extra = dl_args(body.get("args") or {})
        except (ValueError, AttributeError) as e:
            return self.send(400, str(e), "text/plain")
        inv = sorted(d.glob("*_assemblies.tsv"))
        if not inv:
            return self.send(400, "this inventory has no assemblies table", "text/plain")
        cmd = [sys.executable, str(DL_TOOL), "--inventory", str(inv[0]), "-o", str(out)] + extra
        if body.get("dry_run"):
            cmd.append("--dry-run")
        key = (taxon, out.name)
        with LOCK:
            p = DL_JOBS.get(key)
            if p is not None and p.poll() is None:
                return self.send(409, "already running", "text/plain")
            if sum(1 for x in list(JOBS.values()) + list(DL_JOBS.values()) if x.poll() is None) >= MAX_JOBS:
                return self.send(429, f"at most {MAX_JOBS} jobs at a time", "text/plain")
            out.mkdir(parents=True, exist_ok=True)
            log = open(out / "run.log", "w", encoding="utf-8")
            DL_JOBS[key] = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=str(HERE))
        shown = " ".join(["python3", DL_TOOL.name, "--inventory", inv[0].name, "-o", out.name] + extra + (["--dry-run"] if body.get("dry_run") else []))
        return self.send(200, json.dumps({"cmd": shown}))

    def do_POST(self):
        if self.path not in ("/api/run", "/api/dl/run"):
            return self.send(404, "not found", "text/plain")
        origin = self.headers.get("Origin", "")
        if (not self.host_ok() or not self.token_ok({})
                or (origin and origin not in (f"http://127.0.0.1:{self.port}", f"http://localhost:{self.port}"))
                or not self.headers.get("Content-Type", "").startswith("application/json")):
            return self.send(403, "forbidden", "text/plain")
        try:
            body = json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))) or b"{}")
            taxon = safe_name(body.get("taxon"))
        except (ValueError, json.JSONDecodeError) as e:
            return self.send(400, str(e), "text/plain")
        if self.path == "/api/dl/run":
            return self.dl_run(taxon, body)
        d = self.result_dir(taxon)
        d.mkdir(parents=True, exist_ok=True)
        with LOCK:
            p = JOBS.get(taxon)
            if p is not None and p.poll() is None:
                return self.send(409, "already running", "text/plain")
            if sum(1 for x in JOBS.values() if x.poll() is None) >= MAX_JOBS:
                return self.send(429, f"at most {MAX_JOBS} jobs at a time", "text/plain")
            cmd = [sys.executable, str(TOOL), body["taxon"].strip(), "-o", str(d)]
            cmd += ["--no-worms"] if body.get("no_worms") else []
            cmd += ["--all-versions"] if body.get("all_versions") else []
            cmd += ["--update"] if body.get("update") else []
            cmd += ["--refresh"] if body.get("refresh") else []
            if body.get("ncbi_proxy") in ("auto", "env"):
                cmd += ["--ncbi-proxy", body["ncbi_proxy"]]
            log = open(d / "run.log", "w", encoding="utf-8")
            JOBS[taxon] = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=str(HERE))
        return self.send(200, json.dumps({"started": taxon}))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default="genome_inventory_results", help="where result folders live")
    ap.add_argument("--port", type=int, default=8765)
    a = ap.parse_args(argv)
    Handler.data_dir = Path(a.data_dir)
    Handler.port = a.port
    Handler.data_dir.mkdir(parents=True, exist_ok=True)
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    print(f"Genome inventory web UI: http://127.0.0.1:{a.port}  (results in {Handler.data_dir.resolve()})")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
