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
    const res = await fetch("/"+action, {method:"POST", headers:{"Content-Type":"application/json"},
                                        body:JSON.stringify(body), keepalive:action==="theme"});
    if (!res.ok) throw Error((await res.json()).error);
    if (action === "particles") return res.blob();
    return action === "points" || action === "trails" ? new Float64Array(await res.arrayBuffer()) : res.json();
}
function error(message) {
    $("error").textContent = message;
    $("error").hidden = !message;
    if (message) $("error").scrollIntoView({block:"nearest"});
}
const handle = fn => async e => {
    error("");
    try { await fn(e); } catch (exc) { error(exc.message); }
};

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

let previewId=0, planKey, planRequest, dropCount=0;
async function previewInjection(data) {
    const id=++previewId, m=mode(), all=trackAll();
    const target=number("amount")*1000*(m==="rate" ? number("duration") : 1);
    const note=$("rounding");
    note.hidden=!all;
    dropCount=0;
    let masses;
    if (all) {
        const request={mode:m,amount:number("amount"),duration:number("duration"),rho:number("rho"),
            rows:data.map(({diameter,percent})=>({diameter,percent}))};
        const key=JSON.stringify(request);
        if (key!==planKey) {
            planKey=key;
            planRequest=api("drop-counts",request);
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
    } else {
        masses=data.map(r=>m==="count" ? number("rho")*Math.PI/6*(r.diameter*1e-6)**3*r.count*1e6
            : r.percent/100*target);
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
        dropCount=n;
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
    if(path) { $("case").value=path; resetCase(); edited(); await inspect(); }
});
$("inspect").onclick=handle(()=>inspect());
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
        const count=c.sources ? (await api("drop-counts",c)).reduce((n,g)=>n+g.count,0) : c.track_all ? dropCount : null;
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
        $("status").textContent="✓ 計算終了　"+j.name+samplingText(j)+elapsed;
        await historyList();
        await openResult(j.name);
    } else if(j.state==="failed") {
        $("status").textContent="⚠ 計算失敗　ログと投入条件を確認して再試行してください。";
        error(j.error || "計算処理が停止しました。ログを確認してください。");
    } else if(j.state==="cancelled") $("status").textContent="■ 計算を中断しました。結果は保存されていません。";
}
async function historyList() {
    const list=await api("list");
    $("folder").textContent=list.folder;
    $("history").replaceChildren(new Option("結果を選択",""),...list.results.map(n=>new Option(n,n)));
    $("history").value=current;
}
async function openResult(name) {
    pause();
    const s=await api("summary",{name});
    summary=s; geometry=null; current=name;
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
$("particles").onclick=handle(async()=>{
    const link = document.createElement("a");
    link.download=current.replace(/\.drops$/, "-particles.csv");
    link.href=URL.createObjectURL(await api("particles",{name:current}));
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),30000);
});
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
    $("workers").value=s.workers??0;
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
    }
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
window.addEventListener("resize",()=>{if(tab==="viewer" && geometry) viewer.resize();});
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
