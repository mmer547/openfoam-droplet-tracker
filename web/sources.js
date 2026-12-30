"use strict";

const shapes = {inlet:"入口境界面",point:"点",line:"線分",ring:"円周",disk:"円盤",
    shell:"球面",sphere:"球内部",rectangle:"長方形",box:"直方体"};
const sourceLabel = (s,i) => s.name==="領域 "+(i+1) ? s.name : (i+1)+" · "+s.name;
function groupLabel(s,g) {
    return (s.sources ? sourceLabel(s.sources[g.source],g.source)+"　" : "")+g.diameter_um+" µm";
}
function shapeDescription(s) {
    const pair=s.shape==="line" || s.shape==="box";
    const v=a=>"("+a.map(x=>Number(x.toPrecision(8))).join(", ")+")";
    return [shapes[s.shape],s.shape==="inlet" ? "" : v(s.center)+(pair?" → "+v(s.end):"")+" m",
        s.radius ? "半径 "+fmt(s.radius*1000)+" mm" : "",
        s.width ? fmt(s.width*1000)+" × "+fmt(s.height*1000)+" mm　回転 "+s.angle+"°" : "",
        s.normal ? "法線 "+v(s.normal) : ""].filter(Boolean).join("　");
}

// The setup form edits one source at a time. Only the position dialog has a draft.
function createSources() {
    const dialog=$("sourceDialog"), form=$("sourceForm"), select=$("source");
    const initial=()=>({shape:"inlet",name:"領域 1"});
    let list=[initial()], active=0, draft, index, target, view, session=0, revision=0;
    const rates = c => ({mode:c.mode,amount:c.amount,track_all:!!c.track_all,rows:c.rows,velocity:c.velocity});
    const needsInlet = () => list.some(s=>s.shape==="inlet");
    function updateBoundary() {
        const required=needsInlet();
        $("inlet").required=required;
        if(checkedCase) $("inlet").options[0].textContent=required ? "入口を選択" : "指定なし";
        $("inletInteraction").disabled=!required && !$("inlet").value;
        if ($("inletInteraction").disabled) $("inletInteraction").value="escape";
        if (!required) fieldError($("inlet"));
    }
    function refresh() {
        select.replaceChildren(...list.map((s,i)=>new Option(sourceLabel(s,i)+"　"+shapes[s.shape],i)));
        select.value=active;
        $("deleteSource").hidden=list.length===1;
        $("sourceInfo").textContent=shapeDescription(list[active]);
        $("sourceHelp").textContent=list.length>1 ? "全 "+list.length+" 領域から同じ期間に投入します。投入量・粒径・初速度は領域ごとに設定します。"
            : needsInlet() ? "入口の面積に比例して投入します。装置内部への投入は「形状・位置を指定」を開きます。"
            : "指定した領域から投入します。気体の入口は逆流の判定に使います。";
        updateBoundary();
    }
    function saveActive() {
        Object.assign(list[active],rates(settings()));
    }
    function switchTo(next) {
        active=next;
        applyRates(list[active]);
        refresh();
        preview();
    }
    select.onchange=handle(()=>{
        const next=Number(select.value);
        select.value=active;
        saveActive();
        switchTo(next);
    });
    $("deleteSource").onclick=handle(()=>{
        if(list.length<2 || !confirm("「"+list[active].name+"」の投入条件を削除しますか？")) return;
        list.splice(active,1);
        switchTo(Math.min(active,list.length-1));
        edited();
    });
    for(const [key,label] of Object.entries(shapes)) $("shape").add(new Option(label,key));
    const paired=()=>["line","box"].includes(draft.shape);
    function status(text,state="") {
        $("sourceCheck").textContent=text;
        $("sourceCheck").scrollTop=0;
        $("sourceCheck").dataset.state=state;
    }
    function invalidate() {
        revision++;
        view.setPreview([]);
        $("checkSources").disabled=false;
        status("");
    }
    function current() {
        const s={...rates(draft),shape:draft.shape,name:$("sourceName").value.trim()};
        if (draft.id) s.id=draft.id;
        for (const input of $("coordinates").querySelectorAll("input[type=number]")) {
            const {key,axis,scale}=input.dataset;
            const value=input.valueAsNumber/Number(scale);
            if(axis===undefined) s[key]=value;
            else (s[key]??=[])[Number(axis)]=value;
        }
        return s;
    }
    function candidates(s) {
        const data=list.slice();
        data[index]=s;
        return data;
    }
    function redraw() {
        const s=current();
        const valid=[s.center,s.normal,s.end,s.width,s.height,s.radius,s.angle].filter(v=>v!==undefined)
            .flat().every(Number.isFinite) && (!s.normal || Math.hypot(...s.normal)>0);
        if(valid) view.setSources(candidates(s).map(v=>({...v,inlet:$("inlet").value})),index);
    }
    function coordinateFields() {
        const fields=$("coordinates"), shape=draft.shape;
        fields.replaceChildren();
        function numeric(key,axis,scale=1) {
            const input=document.createElement("input");
            Object.assign(input,{type:"number",step:"any",required:true});
            Object.assign(input.dataset,{key,scale});
            if (axis!==undefined) input.dataset.axis=axis;
            else if (key!=="angle") input.min=0;
            const value=axis===undefined ? draft[key] : draft[key][axis];
            input.value=scale===1 ? value : Number((value*scale).toPrecision(15));
            return input;
        }
        function vector(key,title) {
            const set=document.createElement("fieldset"), legend=document.createElement("legend");
            if(paired()) {
                const label=document.createElement("label"), radio=document.createElement("input");
                label.className="pick-target";
                Object.assign(radio,{type:"radio",name:"pick",value:key,checked:key===target});
                radio.onchange=()=>{target=key;};
                label.append(radio,title);
                legend.append(label);
            } else legend.textContent=title;
            const row=document.createElement("div");
            row.className="xyz";
            for(let i=0;i<3;i++) {
                const label=document.createElement("label");
                label.append("XYZ"[i],numeric(key,i));
                row.append(label);
            }
            set.append(legend,row);
            fields.append(set);
        }
        function scalar(key,title,scale=1000) {
            const label=document.createElement("label");
            label.append(title,numeric(key,undefined,scale));
            fields.append(label);
        }
        $("jumpSource").hidden=shape==="inlet";
        $("pickHelp").textContent=shape==="inlet" ? "気体の入口から投入します。図をクリックすると点投入に切り替わります。" :
            paired() ? "図で始点と終点を順にクリックします。修正する点は下で選べます。" :
            "図をクリックするか、座標を数値で入力します。";
        if(shape!=="inlet") vector("center",paired() ? "始点 [m]" : shape==="point" ? "投入点 [m]" : "中心 [m]");
        if(paired()) vector("end","終点 [m]");
        if(["ring","disk","sphere","shell"].includes(shape)) scalar("radius","半径 [mm]");
        if(["ring","disk","rectangle"].includes(shape)) vector("normal","法線ベクトル");
        if(shape==="rectangle") {
            scalar("width","幅 [mm]");
            scalar("height","高さ [mm]");
            scalar("angle","法線まわりの回転角 [°]",1);
        }
        $("shapeHint").textContent=shape==="box" ? "座標軸に平行な直方体です。対角の2点は異なる奥行きにしてください。" :
            shape==="point" ? "すべての液滴を同じ点から投入します。" :
            shape==="inlet" ? "" : "形状内に一様に配置します。位置を確定する前に投入点を確認できます。";
        redraw();
    }
    function pick(v) {
        if(draft.shape==="inlet") $("shape").value=draft.shape="point";
        Object.assign(draft,current());
        draft[target]=v.map(x=>Number(x.toPrecision(10)));
        if(paired() && target==="center") target="end";
        invalidate();
        coordinateFields();
    }
    $("shape").onchange=()=>{
        Object.assign(draft,current(),{shape:$("shape").value});
        target="center";
        invalidate();
        coordinateFields();
    };
    form.querySelector(".source-fields").oninput=e=>{
        if(e.target.type==="radio" || e.target.id==="shape") return;
        invalidate();
        redraw();
    };
    $("jumpSource").onclick=()=>{
        const pos=current()[target];
        if(pos.every(Number.isFinite)) view.centerOn(pos);
    };
    function validated() {
        if(!form.reportValidity()) return;
        const s=current();
        if(!s.name || list.some((v,i)=>i!==index && v.name===s.name)) status("重複しない領域名を入力してください。","error");
        else if(s.normal && !Math.hypot(...s.normal)) status("法線をゼロ以外にしてください。","error");
        else if(["width","height","radius"].some(k=>s[k]<=0)) status("寸法には正の値を入力してください。","error");
        else if(paired() && s.center.every((x,i)=>x===s.end[i])) status("始点と終点を別の位置にしてください。","error");
        else if(s.shape==="box" && s.center.some((x,i)=>x===s.end[i])) status("直方体の2点は X・Y・Z をすべて異なる値にしてください。","error");
        else return s;
    }
    async function open(add) {
        saveActive();
        view??=createPlacement($("placement"),pick,msg=>{$("shapeStatus").textContent=msg;});
        const id=++session;
        index=add ? list.length : active;
        let n=index+1;
        while(list.some(s=>s.name==="領域 "+n || s.id==="s"+n)) n++;
        const source=add ? {...rates(list[active]),shape:"point",id:"s"+n,name:"領域 "+n} : list[active];
        target="center";
        draft={center:[0,0,0],end:[.01,.01,.01],normal:[0,0,1],radius:.005,width:.01,height:.01,angle:0,...source};
        $("sourceTitle").textContent=add ? "投入領域を追加" : "投入位置の設定";
        $("shape").value=draft.shape;
        $("sourceName").value=draft.name;
        $("shapeStatus").textContent=checkedCase ? "装置形状を読み込んでいます…" : "ケース取得後に図から指定できます。";
        dialog.showModal();
        dialog.scrollTop=0;
        form.querySelector(".source-layout").scrollTop=0;
        view.reset();
        invalidate();
        const initialRevision=revision;
        coordinateFields();
        if(!checkedCase) return;
        try {
            const info=await view.load({case:checkedCase,engine:$("engine").value,start:number("start")});
            if(id!==session || !info) return;
            $("shapeStatus").textContent=checkedCase.split(/[\\/]/).at(-1);
            if(revision===initialRevision) {
                const b=info.bounds;
                const size=[0,1,2].map(i=>b[2*i+1]-b[2*i]);
                const scale=Math.min(...size.filter(x=>x>0));
                if(!source.center) draft.center=size.map((x,i)=>b[2*i]+x/2);
                if(!source.end) draft.end=size.map((x,i)=>draft.center[i]+x/5);
                if(!source.radius) draft.radius=scale/10;
                if(!source.width) draft.width=draft.height=scale/5;
                coordinateFields();
                if(source.center) view.centerOn(source.center);
            }
            view.resize();
        } catch(exc) {
            if(id===session) $("shapeStatus").textContent="形状を表示できません。座標入力は可能です。"+exc.message;
        }
    }
    $("editSource").onclick=handle(()=>open(false));
    $("addSource").onclick=handle(()=>open(true));
    $("cancelSource").onclick=()=>dialog.close();
    dialog.onclose=()=>{session++; revision++; view.reset();};
    form.onsubmit=e=>{
        e.preventDefault();
        const s=validated();
        if(!s) return;
        list[index]=s;
        dialog.close();
        active=index;
        refresh();
        edited();
    };
    $("checkSources").onclick=async()=>{
        const s=validated();
        if(!s) return;
        if(!checkedCase) return status("先にケースの境界・物性を取得してください。","error");
        const id=++revision;
        $("checkSources").disabled=true;
        status("全領域の投入点を確認しています…");
        try {
            const sources=candidates(s);
            const {groups,seed}=await api("preview",{...inputs(),sources});
            if(id!==revision) return;
            if($("seed").value==="") previewSeed=seed;
            view.setPreview(groups);
            let failed=false;
            const lines=groups.map(g=>{
                const checked=g.checked??g.count;
                failed||=!!(g.outside || g.overlap);
                return sources[g.source].name+"　"+g.diameter_um+" µm　確認 "+integer(checked)+" / "+integer(g.count)+
                    " 個　有効 "+integer(checked-g.outside-g.overlap)+"　領域外 "+integer(g.outside)+"　壁との重なり "+integer(g.overlap);
            });
            status([failed?"⚠ 無効な点があります。位置や寸法を調整してください。":"確認した点はすべて有効です。計算前に内部投入の全点を検査します。",
                "乱数シード "+seed,...lines].join("\n"),failed?"error":"ok");
        } catch(exc) {if(id===revision) status(exc.message,"error");}
        finally {if(id===revision) $("checkSources").disabled=false;}
    };
    refresh();
    return {
        updateBoundary,
        collect(c) {
            Object.assign(list[active],rates(c));
            if(list.length>1 || !needsInlet() || list[0].name!==initial().name || list[0].id) c.sources=list.slice();
        },
        restore(s) {
            list=s.sources ? structuredClone(s.sources) : [initial()];
            active=0;
            refresh();
        }
    };
}
