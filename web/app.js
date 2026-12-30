"use strict";
const $ = id => document.getElementById(id);
const number = id => $(id).valueAsNumber;
const fmt = n => Number.isFinite(n) ? Number(n.toPrecision(7)).toLocaleString("ja-JP",
    {maximumSignificantDigits:7}) : "—";
const unit = {count:"実液滴数", rate:"質量流量", mass:"総質量"};
const mode = () => $("setupForm").elements.mode.value;
const trackAll = () => mode()!=="count" && $("trackAll").checked;
const integer = n => Number.isSafeInteger(n) ? n.toLocaleString("ja-JP") : "—";
const analysis = createAnalysis($("analysis"));
const viewer = createViewer($("viewer"),group=>api("trails",{name:current,group}));
let tab = "setup", current = "", summary, geometry, renderId = 0, checkedCase = "", pollTimer;
let gasProperties = {};
const darkOS = matchMedia("(prefers-color-scheme: dark)");
function applyTheme() {
    const theme = $("theme").value;
    document.documentElement.dataset.theme = theme==="auto" ? (darkOS.matches ? "dark" : "light") : theme;
    viewer.resize();
}
$("theme").value=document.documentElement.dataset.theme || "dark";
let themeSave=Promise.resolve();
$("theme").onchange=()=>{
    applyTheme();
    const theme=$("theme").value;
    themeSave=themeSave.then(()=>api("theme",{theme})).catch(exc=>{
        if ($("theme").value===theme) error("配色を保存できませんでした。"+exc.message);
    });
};
darkOS.addEventListener("change",applyTheme);
applyTheme();
if (matchMedia("(max-width: 48rem)").matches) {
    for (const details of $("inputs").querySelectorAll("details")) details.open=false;
}
const numeric = ["rho","gas","mu","start","end","dt","duration","interval","seed"];
let previewSeed=null;
$("seed").oninput=()=>{previewSeed=null;};
async function api(action, body = {}) {
    const options = {method:"POST", headers:{"Content-Type":"application/json"},
                     body:JSON.stringify(body), keepalive:action==="theme"};
    const label = {geometry:"装置外形", points:"粒子位置", trails:"粒子の軌跡"}[action];
    for (let attempt=0; ; attempt++) {
        try {
            const res = await fetch("/"+action, options);
            if (!res.ok) throw Error((await res.json()).error);
            if (action === "particles" || action === "inventory") return await res.blob();
            return action === "points" || action === "trails" ? new Float64Array(await res.arrayBuffer()) : await res.json();
        } catch (exc) {
            if (!label || !(exc instanceof TypeError)) throw exc;
            if (attempt) throw Error(label+"を取得できませんでした。起動用のウィンドウが開いているか確認し、空間分布を開き直してください。");
        }
    }
}
function error(message) {
    $("error").textContent = message;
    $("error").hidden = !message;
    if (message) $("error").scrollIntoView({block:"nearest"});
}
function handle(fn) {
    return async e => {
        error("");
        try { await fn(e); } catch (exc) { error(exc.message); }
    };
}

function addRow(diameter="", count=1000, percent="") {
    const row = $("rows").insertRow();
    for (const [label,value,step] of [["粒径 µm",diameter,"any"],["追跡数",count,"1"],["質量比 %",percent,"any"]]) {
        const field = document.createElement("input");
        Object.assign(field, {type:"number", min:step==="1" ? "1":"0", step, required:true, value});
        field.setAttribute("aria-label",label);
        const td = row.insertCell();
        if (step === "any" && td.cellIndex === 2) td.className="ratio";
        td.append(field);
        if (td.cellIndex === 1) {
            const result = document.createElement("span");
            result.className="computed";
            td.append(result);
        }
    }
    row.insertCell();
    const del = document.createElement("button");
    del.type="button";
    del.textContent="×";
    del.setAttribute("aria-label","粒径を削除");
    del.onclick = () => { row.remove(); edited(); };
    row.insertCell().append(del);
    return row;
}
function rows() {
    return [...$("rows").rows].map(r => {
        const [diameter,count,percent] = [...r.querySelectorAll("input")].map(i=>i.valueAsNumber);
        return {diameter,count,percent};
    });
}
function gasText(props, gas, mu) {
    const {rho,nu} = props;
    const density = rho ? rho.value : gas;
    const value = (n, unit) => n>0 && Number.isFinite(n) ? Number(n.toPrecision(8))+" "+unit : "—";
    const describe = (p,n,unit) => (p?.field ? "粒子位置で補間" : value(n,unit))+
        "（"+(p?.source || "手入力")+"）";
    const lines = ["ガス密度　"+describe(rho,density,"kg/m³")];
    if (nu) {
        lines.push("動粘度　"+describe(nu,nu.value,"m²/s"));
        const computed = rho?.field || nu.field ? "粒子ごとに計算" : value(density*nu.value,"Pa·s");
        lines.push("粘性係数　"+computed+"（密度 × 動粘度）");
    } else {
        lines.push("粘性係数　"+describe(props.mu,props.mu ? props.mu.value : mu,"Pa·s"));
    }
    return lines.join("\n");
}
function previewGas() {
    const p = gasProperties;
    $("gasInput").hidden=$("gas").disabled=!!p.rho;
    $("muInput").hidden=$("mu").disabled=!!(p.nu || p.mu);
    $("gasInfo").textContent=checkedCase ? gasText(p,number("gas"),number("mu")) :
        "ケース選択時にガス物性を確認します。OpenFOAM に指定がない値は手入力できます。";
}
const coefficients=["restitution","damping"];
for(const id of coefficients) $(id+"Range").oninput=()=>{ $(id).value=$(id+"Range").value; };
function previewWall() {
    const wall=$("wall").value==="rebound", inlet=$("inletInteraction").value==="rebound";
    const hidden=!wall && !inlet;
    $("restitutionBox").hidden=hidden;
    for(const id of coefficients) {
        $(id).disabled=$(id+"Range").disabled=hidden;
        if (number(id)>=0 && number(id)<=1) $(id+"Range").value=number(id);
    }
    const target=wall && inlet ? "壁と入口" : wall ? "壁" : "入口";
    $("wallHelp").textContent=hidden ? "壁で付着し、入口からの流出は出口と別に集計します。" :
        target+"で反発します。垂直方向の速さは e 倍、面に沿う速さは (1 − μ) 倍になります。";
}
function preview() {
    previewGas();
    previewWall();
    const m = mode(), weighted = m !== "count";
    $("amountBox").hidden = !weighted;
    $("amount").disabled = !weighted;
    $("amount").required = weighted;
    $("amountText").textContent = m==="rate" ? "液体の質量流量 [g/s]" : "液体の総質量 [g]";
    $("trackAllBox").hidden=$("equalMass").hidden=!weighted;
    $("countLabel").textContent = trackAll() ? "液滴数 [個]（自動）" : weighted ? "追跡数 [個]" : "液滴数 [個]";
    $("weightHelp").textContent = trackAll() ? "粒径ごとの質量を1滴の質量で割り、四捨五入します。同じ質量なら粒径が半分になると滴数は約8倍です。"
        : weighted ? "質量比と代表粒子の追跡数を粒径ごとに指定します。液滴数は質量から換算します。"
        : "1 個の追跡粒子を 1 滴として計算します。";
    $("durationHelp").textContent = m==="rate" ? "一定流量で投入します。0 s は指定できません。" : "0 s で一括投入、正の値で均等に連続投入します。";
    $("sampling").hidden=$("workers").disabled=$("cellCache").disabled=$("engine").value!=="vtk";
    $("integration").hidden=$("integrator").disabled=$("contactPath").disabled=$("engine").value==="parcel";
    $("integratorHelp").hidden=$("integrator").value!=="midpoint";
    $("engineHelp").textContent = $("engine").value==="vtk" ? "液滴の半径を考慮して壁面との接触を判定します。定常計算は最終保存場を固定し、非定常計算は保存時刻間を補間します。"
        : "事前に exportCellPoint での出力が必要です。" + ($("engine").value==="parcel" ? " 固定した1時刻のみ使用できます。" : "");
    for (const el of document.querySelectorAll(".ratio")) {
        el.hidden = !weighted;
        if (el.firstElementChild) el.firstElementChild.disabled = !weighted;
    }
    const data = rows(), ratio = data.reduce((a,r)=>a+r.percent,0);
    $("fraction").textContent = weighted ? "質量比の合計　"+fmt(ratio)+" %" : "";
    const invalidRatio = weighted && !(Math.abs(ratio-100)<=1e-8);
    $("fraction").classList.toggle("invalid",invalidRatio);
    if (invalidRatio) $("fraction").textContent+="　合計を 100 % にしてください。";
    data.forEach((r,i) => {
        const row = $("rows").rows[i];
        const percent=row.cells[2].firstElementChild;
        percent.setCustomValidity(r.percent<=0 ? "質量比を正の値にしてください。" :
            invalidRatio && i===0 ? "合計が 100 % になるように調整してください。" : "");
        const field = row.cells[1].firstElementChild;
        field.hidden=field.disabled=trackAll();
        row.cells[1].querySelector(".computed").hidden=!trackAll();
        row.querySelector("button").disabled = data.length===1;
    });
    previewInjection(data);
    const delta = number("dt"), span = number("end")-number("start");
    const step = Math.max(1,Math.ceil(number("interval")/delta-1e-10))*delta;
    const duration=number("duration");
    $("end").setCustomValidity(span<=0 ? "終了時刻は開始時刻より後にしてください。" : "");
    $("duration").setCustomValidity(m==="rate" && duration===0 ? "質量流量を指定するときは正の投入時間が必要です。" :
        span>0 && duration>span+Number.EPSILON*Math.abs(number("end")) ? "投入時間は "+fmt(span)+" s 以下にしてください。" : "");
    for (const field of document.querySelectorAll("#rho,#gas,#mu,#dt,#interval,#amount,.entry td:first-child input")) {
        field.setCustomValidity(field.valueAsNumber<=0 ? "0 より大きな値を指定してください。" : "");
    }
    for (const field of $("inputs").querySelectorAll("[aria-invalid=true]")) fieldError(field);
    $("schedule").textContent = span>0 && Number.isFinite(step) && step>0 && number("interval")>0 && duration>=0 && $("duration").validity.valid ? "投入終了 "+fmt(number("start")+number("duration"))+
        " s　／　"+fmt(step)+" s ごとに保存（最終時刻を含む）" : "時刻と保存間隔を確認してください。";
}

let previewId=0, planKey, planRequest;
async function previewInjection(data) {
    const id=++previewId, m=mode(), all=trackAll();
    const target=number("amount")*1000*(m==="rate" ? number("duration") : 1);
    const note=$("rounding");
    note.hidden=!all;
    if ($("rho").value==="") {
        planKey=null;
        note.hidden=true;
        $("massChart").textContent="液体密度を入力すると質量を表示します。";
        $("nTotal").textContent=$("mTotal").textContent="";
        for(const row of $("rows").rows)
            row.cells[1].querySelector(".computed").textContent=row.cells[3].textContent="—";
        return;
    }
    let masses;
    {
        const request={mode:m,amount:number("amount"),duration:number("duration"),rho:number("rho"),
            track_all:all,rows:data.map(({diameter,count,percent})=>all?{diameter,percent}:{diameter,count,percent})};
        const key=JSON.stringify(request);
        if (key!==planKey) {
            planKey=key;
            planRequest=api("plan",request);
            for (const row of $("rows").rows) {
                row.cells[1].querySelector(".computed").textContent=row.cells[3].textContent="—";
            }
            $("massChart").replaceChildren();
            $("nTotal").textContent=$("mTotal").textContent="";
            note.textContent="液滴数を計算しています…";
        }
        let groups;
        try {
            groups=await planRequest;
        } catch(exc) {
            if(id!==previewId) return;
            planKey=null;
            note.hidden=false;
            note.classList.add("warning");
            note.textContent=exc.message;
            return;
        }
        if(id!==previewId) return;
        data.forEach((r,i)=>{
            r.count=groups[i].count;
            $("rows").rows[i].cells[1].querySelector(".computed").textContent=integer(r.count);
        });
        masses=groups.map(g=>g.mass_kg*g.count*1e6);
    }
    const max = Math.max(...masses), n = data.reduce((a,r)=>a+r.count,0);
    const actual=masses.reduce((a,b)=>a+b,0);
    $("massChart").replaceChildren();
    data.forEach((r,i) => {
        $("rows").rows[i].cells[3].textContent = fmt(masses[i]);
        if (!(max>0) || !Number.isFinite(r.diameter)) return;
        const bar = document.createElement("div");
        bar.className="massbar";
        const track = document.createElement("span"), fill=document.createElement("i");
        fill.style.width = Math.max(0,100*masses[i]/max)+"%";
        track.append(fill);
        bar.append(fmt(r.diameter)+" µm",track,fmt(masses[i]));
        $("massChart").append(bar);
    });
    if (!all && !(max>0)) $("massChart").textContent = m!=="count" ? "投入量と質量比を入力してください。" : "液体密度を入力すると質量を表示します。";
    $("nTotal").textContent = (all ? "全滴追跡　" : "追跡粒子　")+integer(n)+" 個";
    $("mTotal").textContent = (all ? "丸め後　" : "合計　")+fmt(actual)+" mg";
    if (all) {
        const zero=data.filter(r=>!r.count).map(r=>fmt(r.diameter)+" µm");
        const diff=actual-target;
        note.classList.toggle("warning",zero.length>0 || n>=100000);
        note.textContent="指定 "+fmt(target)+" mg　差 "+(diff>0?"+":"")+fmt(diff)+" mg"+
            (zero.length ? "\n"+zero.join("、")+" は0滴です。"+(!n?"投入量を増やしてください。":"") : "")+
            (n>=100000 ? "\n全滴の追跡には多くのメモリと保存容量が必要です。" : "");
    }
}
function caseState(message) {
    $("caseName").textContent=checkedCase ? checkedCase.split(/[\\/]/).slice(-2).join("/") : $("case").value.trim() ? "境界・物性を取得してください" : "ケースを選択";
    $("caseState").classList.toggle("ready",!!checkedCase);
    $("caseState").textContent=message;
}
function fieldError(field) {
    const existing=field.nextElementSibling;
    if (existing?.classList.contains("field-error")) existing.remove();
    field.removeAttribute("aria-invalid");
    if (!field.willValidate || field.validity.valid) return;
    const note=document.createElement("span");
    note.className="field-error";
    const hint=field.validity.badInput ? "数値を入力してください。例 1.2e-3" :
        field.validity.valueMissing ? (field.id==="case" ? "「参照」から .foam ファイルを選択してください。" :
            field.id==="inlet" ? "境界を取得し、入口を選択してください。" : "値を入力してください。") :
        field.validity.stepMismatch ? "整数を入力してください。" :
        field.validity.rangeUnderflow ? field.min+" 以上の値を指定してください。" :
        field.validity.rangeOverflow ? field.max+" 以下の値を指定してください。" : field.validationMessage;
    note.textContent="⚠ "+hint;
    field.setAttribute("aria-invalid","true");
    field.after(note);
}
$("setupForm").addEventListener("invalid",e=>{
    fieldError(e.target);
    const section=e.target.closest("details");
    if (section) section.open=true;
},true);
function edited() {
    if (!$("exported").hidden) {
        $("exported").hidden=true;
        $("exchangeStatus").textContent="条件が変わりました。再度保存してください。";
    }
    if (summary) $("stale").hidden=false;
    $("defaultsStatus").textContent="";
    preview();
}
$("setupForm").oninput=e=>{if(e.target.id!=="source") edited();};
$("add").onclick=()=>{const r=addRow(); edited(); r.querySelector("input").focus();};
$("equalMass").onclick=()=>{
    const list=$("rows").rows;
    for (const r of list) r.cells[2].firstElementChild.value=100/list.length;
    edited();
};
function syncOutlets() {
    sources.updateBoundary();
    previewWall();
    for (const el of $("outlets").querySelectorAll("input")) {
        el.disabled=el.value===$("inlet").value;
        if(el.disabled) el.checked=false;
    }
}
$("inlet").onchange=syncOutlets;
function resetCase() {
    previewSeed=null;
    checkedCase="";
    caseState("「参照」から .foam ファイルを開くか、パスを入力して境界・物性を取得します。");
    gasProperties={};
    previewGas();
    $("inlet").replaceChildren(new Option("境界・物性を取得してください",""));
    $("outlets").textContent="境界の取得後に選択できます";
}
$("case").addEventListener("input", resetCase);
async function inspect(saved) {
    const path=$("case").value.trim().replace(/^"|"$/g,"");
    if (!path) { $("case").focus(); throw Error("ケースの .foam ファイルを指定してください。"); }
    const requested=$("case").value;
    let info;
    try {
        caseState("境界・物性を取得しています…");
        info=await api("case",{case:path});
    } catch(exc) {
        if (requested!==$("case").value) return;
        resetCase();
        caseState("⚠ 取得できませんでした。ケースのパスを確認して再試行してください。");
        throw exc;
    }
    if (requested!==$("case").value) return;
    if (!info.gas_properties) {
        resetCase();
        throw Error("物性の自動取得にはアプリの再起動が必要です。起動した端末で Ctrl+C を押し、start_droplet.cmd を開いてください。");
    }
    $("case").value=checkedCase=info.case;
    if (saved) $("exchangeStatus").textContent="取得した境界と物性を確認してください。";
    caseState("✓ 境界・物性を取得しました。入口と出口を確認してください。");
    if (summary) $("stale").hidden=!!saved;
    gasProperties=info.gas_properties;
    previewGas();
    const inlet = saved ? saved.inlet : info.patches.find(([p])=>/^inlet/i.test(p))?.[0];
    $("inlet").replaceChildren(new Option("入口を選択",""));
    $("outlets").replaceChildren();
    for (const [name,kind] of info.patches) {
        const label = document.createElement("label"), box=document.createElement("input");
        Object.assign(box,{type:"checkbox",value:name,checked:saved ? saved.outlets.includes(name):/^outlet/i.test(name)});
        label.append(box,name+" ("+kind+")");
        $("outlets").append(label);
        $("inlet").add(new Option(name+" ("+kind+")",name,false,name===inlet));
    }
    syncOutlets();
    fieldError($("case"));
    if ($("inlet").value) fieldError($("inlet"));
    preview();
}
$("choose").onclick=handle(async()=>{
    const {path}=await api("choose");
    if(path) { imported=null; $("case").value=path; resetCase(); edited(); await inspect(); }
});
$("inspect").onclick=handle(()=>inspect(imported));
function vec(id) {
    const v=$(id).value.trim().split(/[\s,]+/).map(Number);
    if (v.length!==3 || !v.every(Number.isFinite)) throw Error("初速度と重力加速度は X Y Z の順に3つの数値を入力してください。");
    return v;
}
function settings() {
    const c=Object.fromEntries(numeric.map(k=>[k,$(k).value==="" ? null : number(k)]));
    const data=rows();
    if(trackAll()) {
        c.track_all=true;
        for(const r of data) delete r.count;
    }
    return {...c,wall:$("wall").value,engine:$("engine").value,mode:mode(),
        ...($("engine").value==="parcel"?{}:{integrator:$("integrator").value,contact_path:$("contactPath").value}),
        workers:Number($("workers").value),cell_cache_size:$("cellCache").value==="" ? 0 : number("cellCache"),
        amount:$("amount").value==="" ? null : number("amount"),inlet_interaction:$("inletInteraction").value,
        restitution:number("restitution"),tangential_damping:number("damping"),
        gravity:vec("gravity"),velocity:$("velocity").value.trim()?vec("velocity"):null,rows:data};
}
function inputs() {
    const c=settings();
    if (!$("seed").validity.valid) throw Error("乱数シードは空欄にするか、0 以上の整数を指定してください。");
    c.seed??=previewSeed;
    sources.collect(c);
    if ($("gas").disabled) c.gas=null;
    if ($("mu").disabled) c.mu=null;
    if ($("restitution").disabled) {
        delete c.restitution;
        delete c.tangential_damping;
    }
    return {...c,case:checkedCase,inlet:$("inlet").value||null,
        outlets:[...$("outlets").querySelectorAll(":checked")].map(el=>el.value)};
}
$("setupForm").onsubmit=async e=>{
    e.preventDefault();
    error("");
    try {
        const c=inputs();
        if (!checkedCase || !c.outlets.length) throw Error("境界・物性を取得し、流出先を選択してください。");
        $("inputs").disabled=true;
        const count=(await api("plan",c)).reduce((n,g)=>n+g.count,0);
        if (count===0) throw Error("粒径別の液滴数と投入質量を確認してください。");
        if (count>=100000 &&
            !confirm(integer(count)+" 個を追跡します。メモリや保存容量が不足する場合があります。計算を開始しますか？")) {
            $("inputs").disabled=false;
            return;
        }
        const job=await api("start",c);
        previewSeed=null;
        await report(job);
    } catch(exc) { $("inputs").disabled=false; error(exc.message); }
};
$("stop").onclick=handle(async()=>report(await api("stop")));
function samplingText(s) {
    return s.cache_used ? "　CPU "+s.workers_used+" 並列　キャッシュ上限 "+integer(s.cache_used)+" セル" : "";
}
async function report(j) {
    clearTimeout(pollTimer);
    const running=["running","stopping","saving"].includes(j.state);
    $("inputs").disabled=running;
    if (j.state==="running" && $("job").dataset.state!=="running") requestAnimationFrame(()=>$("stop").focus());
    $("reuse").disabled=running;
    $("stop").hidden=j.state!=="running";
    $("progress").hidden=!running;
    $("job").hidden=j.state==="idle";
    $("job").dataset.state=j.state;
    $("logPanel").hidden=!j.log;
    $("log").textContent=j.log||"";
    const elapsed=j.elapsed==null ? "" : "　経過 "+Math.floor(j.elapsed)+" 秒";
    if(running) {
        const pct=(j.group+(j.time-j.start)/(j.end-j.start))/j.total;
        const eta=j.elapsed>=5 && pct>0 && pct<1 ? "　残り約 "+Math.ceil(j.elapsed*(1-pct)/pct)+" 秒" : "";
        $("progress").value=pct;
        $("status").textContent=j.state==="running" ?
            "計算中　"+j.diameters[j.group]+" µm　("+ (j.group+1)+" / "+j.total+")　"+fmt(j.time)+" s　"+Math.floor(100*pct)+" %"
            +samplingText(j)+elapsed+eta
            : j.state==="stopping" ? "中断しています…" : "結果を保存しています…";
        pollTimer=setTimeout(handle(async()=>report(await api("status"))),450);
    } else if(j.state==="done") {
        $("status").textContent=(j.error?"⚠ 品質不合格・診断用　":"✓ 計算終了　")+j.name+samplingText(j)+elapsed;
        await historyList();
        await openResult(j.name);
    } else if(j.state==="failed") {
        $("status").textContent="⚠ 計算失敗　ログと投入条件を確認して再試行してください。";
        error(j.error || "計算処理が停止しました。ログを確認してください。");
    } else if(j.state==="cancelled") $("status").textContent="■ 計算を中断しました。途中の計算結果は採用できません。";
}
async function historyList() {
    const list=await api("list");
    $("folder").textContent=list.folder;
    $("history").replaceChildren(new Option("結果を選択",""),...list.results.map(n=>new Option(n,n)));
    $("history").value=current;
    const base=$("baseline").value;
    $("baseline").replaceChildren(new Option("基準を選択",""),...list.results.map(n=>new Option(n,n)));
    if (list.results.includes(base)) $("baseline").value=base;
}
async function openResult(name) {
    pause();
    const s=await api("summary",{name});
    summary=s; geometry=null; current=name;
    if ($("baseline").value===name) $("baseline").value="";
    for(const o of $("baseline").options) o.disabled=o.value===name;
    const r=s.report, status=$("qualityStatus");
    status.classList.toggle("warning",!!r && r.quality_status!=="passed");
    status.textContent=r ? [
        r.case_id+" ／ "+r.run_id, r.quality_status==="passed"?"収支検査合格":"⚠ 品質不合格・診断用",
        "実行 "+r.execution_status, "反復収束 "+r.convergence_status, "実験検証 "+r.validation_status,
        r.eligible_for_ranking?"順位付け対象":"順位付け対象外（実験検証・目的値の承認なし）",
        ...[...r.errors,...r.warnings].map(x=>x.message)
    ].join("　") : "単体の .drops　実行履歴なし・品質未確認";
    $("stale").hidden=true;
    $("history").value=name;
    $("history").title=name;
    $("groupLabel").textContent=s.sources?"領域・粒径":"粒径";
    $("group").replaceChildren(new Option(s.sources?"全領域・全粒径":"全粒径","-1"),
        ...s.groups.map((g,i)=>new Option(groupLabel(s,g),i)));
    $("time").max=s.times.length-1;
    $("time").value=s.times.length-1;
    $("play").disabled=s.times.length<2;
    $("title").textContent=s.case.split(/[\\/]/).slice(-2).join("/");
    const field = !s.flow_times ? "旧結果・使用した速度場の記録なし" :
        s.steady ? "定常場固定（反復 "+s.flow_times[0]+"）" :
        s.flow_times.length===1 ? "固定場（"+s.flow_times[0]+" s）" :
        "時間補間（"+s.flow_times[0]+" ～ "+s.flow_times.at(-1)+" s）";
    const wall=s.wall==="stick" ? "完全付着" : "反発";
    const contact=["radius-slide","radius","finite-radius-mitre"].includes(s.contact_model)
        ? "半径を考慮" : "点粒子";
    const inlet=s.inlet_interaction==="rebound" ? "反発" : "流出";
    const integration=s.engine==="parcel" ? "" : "　時間積分 "+(s.integrator==="midpoint"?"中点評価":"始点評価");
    const path=s.engine==="parcel" ? "" : "　境界との交差判定 "+(s.contact_path==="curve"?"曲線":"線分");
    const coeffs=wall==="反発" || inlet==="反発" ? "　e = "+(s.restitution??1)+"、μ = "+(s.tangential_damping??0) : "";
    const conditions=[s.sources?s.sources.length+" 領域":unit[s.mode]+(s.track_all?"（全滴追跡）":""),"液体密度 "+s.rho+" kg/m³",
        "壁 "+wall+"（"+contact+"）","入口 "+(s.inlet?inlet:"指定なし"),coeffs.trim(),field];
    $("condition").replaceChildren(...conditions.filter(Boolean).map(text=>{
        const part=document.createElement("span");
        part.textContent=text;
        return part;
    }));
    const sourceParams=(s.sources||[s]).map((src,i)=>{
        const amount=unit[src.mode]+(src.mode==="count"?"":" "+src.amount+(src.mode==="mass"?" g":" g/s"));
        const velocity=src.velocity?src.velocity.join(" ")+" m/s":"投入点の気流速度";
        const label=s.sources?sourceLabel(src,i)+"　"+shapeDescription(src)+"　":"";
        return label+amount+(src.track_all?"（全滴追跡）":"")+"　初速 "+velocity;
    });
    $("params").textContent=[
        name+"　"+s.case,
        "入口 "+(s.inlet?s.inlet+"（"+inlet+"）":"指定なし")+"　出口 "+s.outlets.join(", ")+"　壁 "+s.walls.join(", ")+"（"+wall+"）"+coeffs,
        "追跡 "+s.engine+" / sphereDrag"+integration+"　壁面判定 "+contact+path+samplingText(s),
        gasText(s.gas_properties || {}, s.gas, s.mu),
        "重力 "+s.gravity.join(" ")+" m/s²",
        "追跡 "+s.start+" ～ "+s.end+" s　刻み "+s.dt+" s　保存 "+s.stride+" ステップごと　乱数シード "+s.seed+" から順番",
        "投入時間 "+s.duration+" s　投入総質量 "+fmt(s.groups.reduce((a,g)=>a+g.mass_kg*g.count,0)*1e6)+" mg",
        ...sourceParams,
        ...s.groups.map(g=>{
            const src=s.sources?.[g.source]||s;
            const ratio=src.rows.find(r=>r.diameter===g.diameter_um)?.percent;
            return groupLabel(s,g)+"　追跡 "+integer(g.count)+" 個　"+fmt(g.weight)+" 滴/個　"+
                fmt(g.mass_kg*g.count*1e6)+" mg"+(src.mode==="count"?"":"　指定質量比 "+ratio+" %")+
                (g.midpoint_fallbacks==null?"":"　始点評価に戻った回数 "+integer(g.midpoint_fallbacks)+" 回");
        })
    ].join("\n");
    await show(tab==="viewer"?"viewer":"analysis");
}
$("history").onchange=handle(async()=>{
    if($("history").value) await openResult($("history").value);
    else {current="";summary=null;geometry=null;$("history").title="";await show("setup");}
});
async function saveCSV(name, section) {
    const link = document.createElement("a");
    link.download=section==="inventory"?"droplet-inventory.csv":name.replace(/\.drops$/, "-particles.csv");
    link.href=URL.createObjectURL(await api(section,{name}));
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),30000);
}
$("particles").onclick=handle(()=>saveCSV(current,"particles"));
function applyRates(s) {
    $("amount").value=s.amount??"";
    $("setupForm").elements.mode.value=s.mode;
    $("trackAll").checked=!!s.track_all;
    $("velocity").value=s.velocity?.join(" ")||"";
    $("rows").replaceChildren();
    s.rows.forEach(r=>addRow(r.diameter??"",s.track_all ? 1000 : r.count??"",r.percent??""));
}
function applySettings(s) {
    previewSeed=null;
    for(const k of [...numeric,"engine","wall"]) {
        if(k==="gas" && s.gas_properties?.rho) continue;
        if(k==="mu" && (s.gas_properties?.nu || s.gas_properties?.mu)) continue;
        $(k).value=s[k]??"";
    }
    $("restitution").value=s.restitution??1;
    $("integrator").value=s.integrator??"start";
    $("contactPath").value=s.contact_path??(s.engine==="parcel"?"curve":"chord");
    if(s.workers && ![...$("workers").options].some(o=>Number(o.value)===s.workers))
        $("workers").add(new Option(String(s.workers),s.workers));
    $("workers").value=s.workers??0;
    $("exported").hidden=true;
    $("cellCache").value=s.cell_cache_size||"";
    $("damping").value=s.tangential_damping??0;
    $("inletInteraction").value=s.inlet_interaction??"escape";
    $("gravity").value=s.gravity.join(" ");
    applyRates(s.sources?.[0]||s);
    if (checkedCase) sources.updateBoundary();
    if (summary) $("stale").hidden=false;
    preview();
}
$("reuse").onclick=handle(async()=>{
    if ($("inputs").disabled) throw Error("計算中は条件を変更できません。");
    const s=summary;
    imported=s;
    $("reuse").closest("details").open=false;
    $("case").value=s.case;
    $("defaultsStatus").textContent="";
    resetCase(); sources.restore(s); applySettings(s); await show("setup"); await inspect(s);
});
async function defaults(action) {
    const save=action==="save", clear=action==="clear";
    if (save) {
        for (const field of $("inputs").querySelectorAll("input")) {
            if (["case","rho","gas","mu"].includes(field.id) && !field.value && !field.validity.badInput) continue;
            if (!field.reportValidity()) return;
        }
    }
    if (clear && !confirm("保存したデフォルトを削除し、ケースと入出口名以外を初期設定に戻しますか？")) return;
    const data=save ? {settings:settings()} : clear ? {settings:null} : {};
    $("inputs").disabled=true;
    $("defaultsStatus").textContent="";
    try {
        const saved=await api("defaults",data);
        $("loadDefaults").disabled=$("clearDefaults").disabled=!saved;
        if (!save && (saved || clear)) applySettings(saved || initialSettings);
        $("defaultsStatus").textContent=saved ? (save ? "保存しました。" : "デフォルトを適用しました。") :
            clear ? "初期設定に戻しました。" : action==="load" ? "保存された条件はありません。" : "";
    } finally {
        $("inputs").disabled=false;
    }
}
$("saveDefaults").onclick=handle(()=>defaults("save"));
$("loadDefaults").onclick=handle(()=>defaults("load"));
$("clearDefaults").onclick=handle(()=>defaults("clear"));
async function show(next) {
    if(next==="setup" || !summary) pause();
    tab=next;
    document.querySelectorAll("nav button").forEach(b=>{
        if (b.dataset.tab===tab) b.setAttribute("aria-current","page");
        else b.removeAttribute("aria-current");
    });
    $("setup").hidden=tab!=="setup";
    $("results").hidden=tab==="setup"||!summary;
    $("empty").hidden=tab==="setup"||!!summary;
    $("reuse").disabled=$("inputs").disabled;
    await render();
}
async function render() {
    clearTimeout(playTimer);
    const id=++renderId;
    $("analysis").hidden=tab!=="analysis";
    $("viewer").hidden=tab!=="viewer";
    $("movie").disabled=true;
    $("loading").hidden=true;
    if(!summary||tab==="setup") return;
    const frame=number("time"), group=Number($("group").value);
    $("prev").disabled=frame===0;
    $("next").disabled=frame===summary.times.length-1;
    if(tab==="analysis") {
        analysis.update(summary,frame,group,i=>{$("group").value=i;render();});
    } else {
        if (!geometry || !playing) {
            $("loading").hidden=false;
            $("viewer").style.visibility="hidden";
        }
        let shape, points;
        try {
            geometry ??= api("geometry",{name:current});
            [shape,points]=await Promise.all([geometry,api("points",{name:current,frame,group})]);
        } catch(exc) {
            if(id!==renderId) return;
            pause();
            geometry=null;
            $("loading").hidden=true;
            throw exc;
        }
        if(id!==renderId) return;
        geometry=shape;
        viewer.update(summary,geometry,points,frame,group);
        $("loading").hidden=true;
        $("viewer").style.visibility="visible";
        viewer.resize();
        $("movie").disabled=summary.times.length<2;
    }
    if ($("comparison").open) await compareSaved(id,frame,group);
    if(id!==renderId) return;
    $("clock").textContent=fmt(summary.times[frame])+" s";
    $("time").setAttribute("aria-valuetext",$("clock").textContent);
    if(!playing) return;
    if(frame===summary.times.length-1) return pause();
    // Queue only after this frame has loaded. Never skip a saved state.
    playTimer=setTimeout(handle(()=>{
        $("time").stepUp();
        return render();
    }),200);
}
for(const b of document.querySelectorAll("nav button")) b.onclick=handle(()=>show(b.dataset.tab));
$("group").onchange=handle(render);
let slideTimer, playTimer, playing=false;
function pause() {
    clearTimeout(playTimer);
    clearTimeout(slideTimer);
    playing=false;
    $("play").textContent="▶ 再生";
}
$("play").onclick=handle(async()=>{
    if(playing) return pause();
    clearTimeout(slideTimer);
    if(number("time")===summary.times.length-1) $("time").value=0;
    playing=true;
    $("play").textContent="Ⅱ 一時停止";
    await render();
});
$("time").oninput=()=>{
    pause();
    if (tab==="viewer") slideTimer=setTimeout(handle(render),65);
    else handle(render)();
};
$("prev").onclick=handle(()=>{pause();$("time").stepDown();return render();});
$("next").onclick=handle(()=>{pause();$("time").stepUp();return render();});
$("movie").onclick=handle(async()=>{
    const output=document.createElement("canvas");
    const mimeType=window.MediaRecorder && output.captureStream &&
        ["video/mp4;codecs=avc1.420033","video/webm;codecs=vp8","video/webm"]
            .find(type=>MediaRecorder.isTypeSupported(type));
    if (!mimeType) throw Error("このブラウザでは動画を保存できません。Edge または Chrome をお試しください。");
    pause();
    const dialog=$("movieDialog"), progress=$("movieProgress"), name=current, id=renderId;
    const extension=mimeType.startsWith("video/mp4") ? "mp4" : "webm";
    const chunks=[];
    let recorder, stream, failure, cancelled=false;
    function cancel(e) {
        e.preventDefault();
        cancelled=true;
        $("movieStatus").textContent="中止しています…";
    }
    dialog.oncancel=$("cancelMovie").onclick=cancel;
    progress.max=summary.times.length;
    progress.value=0;
    $("movieStatus").textContent="準備中…";
    dialog.showModal();
    function check() {
        if (cancelled) throw Error("中止");
        if (failure) throw failure;
        if (id!==renderId) throw Error("表示結果が変わったため動画の保存を中止しました。");
    }
    try {
        let stopped;
        await viewer.movieFrames(output,async(frame,group)=>{
            check();
            const data=await api("points",{name,frame,group});
            check();
            if (!frame) {
                stream=output.captureStream(10);
                recorder=new MediaRecorder(stream,{mimeType,videoBitsPerSecond:6000000});
                recorder.ondataavailable=e=>{if (e.data.size) chunks.push(e.data);};
                recorder.onerror=e=>{failure=e.error || Error("動画を作成できませんでした。");};
                stopped=new Promise(resolve=>{recorder.onstop=resolve;});
                recorder.start();
            }
            return data;
        },async frame=>{
            progress.value=frame+1;
            $("movieStatus").textContent=extension.toUpperCase()+"　"+progress.value+" / "+progress.max+" 時刻";
            await new Promise(resolve=>setTimeout(resolve,200));
            check();
        });
        recorder.stop();
        await stopped;
        check();
        if (!chunks.length) throw Error("動画データを取得できませんでした。");
        const link=document.createElement("a");
        link.download=name.replace(/(\/result)?\.drops$/,"")+"-particles."+extension;
        link.href=URL.createObjectURL(new Blob(chunks,{type:mimeType}));
        link.click();
        setTimeout(()=>URL.revokeObjectURL(link.href),30000);
    } catch(exc) {
        if (!cancelled) throw exc;
    } finally {
        if (recorder?.state==="recording") recorder.stop();
        stream?.getTracks().forEach(track=>track.stop());
        dialog.close();
    }
});
window.addEventListener("resize",()=>{if(tab==="viewer" && geometry) viewer.resize();});
let imported=null;
$("requestPath").oninput=e=>{ e.stopPropagation(); $("exported").hidden=true; };
$("case").addEventListener("input",()=>{ imported=null; });
$("importRequest").onclick=handle(async()=>{
    const path=$("requestPath").value.trim().replace(/^"|"$/g,"");
    const {config,case_id}=await api("import",{path});
    resetCase();
    imported=config;
    $("case").value=config.case;
    sources.restore(config);
    applySettings(config);
    $("exported").hidden=true;
    $("exchangeStatus").textContent="条件を読込みました　"+case_id+"　再計算前に「境界・物性を取得」を押してください。";
    caseState("読込済み　入口 "+(config.inlet||"なし")+" ／ 出口 "+config.outlets.join("、"));
});
async function exportConditions(operation) {
    if (!$("setupForm").reportValidity()) return;
    if (!checkedCase) throw Error("先に境界・物性を取得してください。");
    const data=await api("export",{config:inputs(),operation});
    $("requestPath").value=data.path;
    $("command").value=data.command;
    $("exported").hidden=false;
    if ($("seed").value==="") previewSeed=data.seed;
    $("exchangeStatus").textContent=(operation==="run"?"計算":"検証")+"用に保存しました。シード "+data.seed+"。再実行ごとに新しく保存してください。";
}
$("exportRequest").onclick=handle(()=>exportConditions("run"));
$("exportValidation").onclick=handle(()=>exportConditions("validate"));
$("copyCommand").onclick=handle(async()=>{
    $("command").select();
    try {
        await navigator.clipboard.writeText($("command").value);
        $("exchangeStatus").textContent="コピーしました。";
    } catch {
        $("exchangeStatus").textContent="選択中のコマンドを Ctrl+C でコピーしてください。";
    }
});
$("refreshResults").onclick=handle(historyList);
$("baseline").onchange=handle(render);
$("comparison").ontoggle=handle(async()=>{ if ($("comparison").open) await render(); });

function conditionDiff(a,b) {
    const keys=["rho","gas","mu","nu","gravity","engine","contact_model","integrator","contact_path",
        "inlet","outlets","wall","inlet_interaction","restitution","tangential_damping","start","end",
        "duration","dt","interval","seed","case","flow_times","gas_properties","workers_used","cache_used"];
    const units={rho:"kg/m³",gas:"kg/m³",mu:"Pa·s",nu:"m²/s",gravity:"m/s²",start:"s",end:"s",
        duration:"s",dt:"s",interval:"s",center:"m",radius:"m",width:"m",height:"m",
        velocity:"m/s",diameter:"µm",percent:"%",angle:"°"};
    const lines=[];
    function compare(x,y,key,path,unit=units[key]) {
        if (JSON.stringify(x)===JSON.stringify(y)) return;
        if(x && y && typeof x==="object" && typeof y==="object" && !unit) {
            for(const k of new Set([...Object.keys(x),...Object.keys(y)]))
                compare(x[k],y[k],k,path+"."+k,k==="end"?"m":k==="amount"?(x.mode===y.mode?(x.mode==="rate"?"g/s":"g"):"g または g/s"):undefined);
        } else {
            lines.push(path+(unit?" ["+unit+"]":"")+"　"+(JSON.stringify(x)??"—")+" → "+(JSON.stringify(y)??"—"));
        }
    }
    for(const k of keys) compare(a[k],b[k],k,k);
    const inject=s=>s.sources||[{id:"s1",shape:"inlet",rows:s.rows,mode:s.mode,velocity:s.velocity,track_all:s.track_all,amount:s.amount}];
    const oldSources=inject(a), newSources=inject(b);
    for(let i=0;i<Math.max(oldSources.length,newSources.length);i++) {
        const src=newSources[i]||oldSources[i];
        compare(oldSources[i],newSources[i],"source","領域 "+(i+1)+" ("+(src.id||src.name)+")");
    }
    return lines.length ? "条件差（A → B）\n"+lines.join("\n") : "記録済みの比較項目に差はありません。";
}

async function compareSaved(id,frame,group) {
    const ref=$("baseline").value, box=$("comparisonTable"), note=$("comparisonNote");
    box.replaceChildren();
    $("differences").textContent="";
    note.textContent="比較する基準を選択してください。";
    if(!ref || ref===current) return;
    const a=await api("summary",{name:ref}), b=summary;
    if (id!==renderId) return;
    $("differences").textContent=conditionDiff(a,b)+(b.changeReason?"\nB の変更理由　"+b.changeReason:"");
    const t=b.times[frame], at=a.times.findIndex(u=>Math.abs(t-u)<=1e-12*Math.max(1,Math.abs(t)));
    const source=(s,g)=>s.sources?.[g.source]?.id??s.sources?.[g.source]?.name??"s1";
    const i=group<0?-1:a.groups.findIndex(g=>source(a,g)===source(b,b.groups[group]) && g.diameter_um===b.groups[group].diameter_um);
    if(at<0 || (group>=0 && i<0) || a.start!==b.start) {
        note.textContent="開始時刻・保存時刻・対象の領域と粒径を合わせてください。";
        return;
    }
    const [left,right]=await Promise.all([api("balance",{name:ref,frame:at,group:i}),
                                          api("balance",{name:current,frame,group})]);
    if(id!==renderId) return;
    note.textContent="B は表示中の結果。"+fmt(t)+" s 時点の量。差は B − A。— は記録なし。";
    const table=document.createElement("table");
    const header=table.createTHead().insertRow();
    for(const text of ["区分","量","基準 A","表示中 B","差 B − A"]) {
        const th=document.createElement("th"); th.textContent=text; header.append(th);
    }
    const body=table.createTBody();
    const labels={injected:"累積投入",active:"浮遊",deposited:"付着",outside:"追跡不能",boundary:"その他境界",inlet_escape:"入口再流出"};
    for (const key of new Set([...Object.keys(left),...Object.keys(right)])) {
        for (const [field,label] of [["tracked","追跡数"],["drops","換算滴数"],["kg","質量 [kg]"]]) {
            const row=body.insertRow(), th=document.createElement("th");
            th.textContent=labels[key]||key.replace(/^outlet:/,"出口 ");
            row.append(th); row.insertCell().textContent=label;
            const x=left[key]?.[field],y=right[key]?.[field];
            for(const v of [x,y,y-x]) row.insertCell().textContent=Number.isFinite(v)?String(Number(v.toPrecision(10))):"—";
        }
    }
    box.append(table);
}

addRow(20,1000,50);
addRow(100,1000,50);
const sources=createSources();
preview();
const initialSettings=settings();
handle(async()=>{
    try { await defaults("startup"); } catch(exc) { error(exc.message); }
    await historyList();
    const s=await api("status");
    if (s.state!=="done") await report(s);
})();
