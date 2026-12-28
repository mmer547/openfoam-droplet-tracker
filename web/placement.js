// Orthographic placement in world coordinates (metres). Flow sampling is optional.
window.createPlacement = function createPlacement(container, onPick, onError) {
    const root = document.createElement("div");
    root.className = "placement";
    root.innerHTML = `
      <div class="pl-row">
        <div class="pl-tabs" role="group" aria-label="投入位置の表示方向">
          <button type="button" data-axis="2">XY</button>
          <button type="button" data-axis="1">XZ</button>
          <button type="button" data-axis="0">YZ</button>
          <button type="button" data-axis="-1">3D</button>
        </div>
        <div class="pl-tabs">
          <button type="button" data-el="out" aria-label="縮小">−</button>
          <button type="button" data-el="in" aria-label="拡大">＋</button>
          <button type="button" data-el="reset">視点を戻す</button>
        </div>
      </div>
      <div class="pl-controls" data-el="slice">
        <label><span data-el="plane"></span><input type="number" step="any" data-el="depth"></label>
        <input type="range" data-el="slider" min="0" max="1000" value="500" aria-label="断面位置">
      </div>
      <div class="pl-controls" data-el="surface" hidden>
        <label>表面からの距離 [mm]<input data-el="offset" type="number" step="any" value="0"></label>
        <span class="muted">正値で手前の面から内向き</span>
      </div>
      <div class="pl-stage">
        <canvas tabindex="0" aria-label="投入位置。矢印キーで移動、3D では回転、Shift と矢印キーで移動。＋と−で拡大縮小、Home で視点を戻します。"></canvas>
        <div class="pl-readout" data-el="cursor"></div>
      </div>
      <div class="pl-flow" data-el="flow">
        <label><input type="checkbox" data-el="speed">断面の流速 |U| [m/s]</label>
        <div class="pl-ramp" data-el="ramp" hidden>
          <span data-el="min"></span><i></i><span data-el="max"></span>
          <span class="muted" data-el="time"></span>
        </div>
        <span data-el="status" class="muted" role="status"></span>
      </div>
      <div data-el="key" hidden>○ 投入可能　<span class="pl-alert">■ 領域外または壁との重なり</span></div>
      <div class="pl-info" data-el="help"></div>
      <div class="pl-alert" data-el="warning" role="status"></div>`;
    container.replaceChildren(root);
    const ui = Object.fromEntries([...root.querySelectorAll("[data-el]")].map(el=>[el.dataset.el,el]));
    const buttons = [...root.querySelectorAll("[data-axis]")];
    const canvas = root.querySelector("canvas"), ctx = canvas.getContext("2d");
    const eye = [[1,0,0],[0,1,0],[0,0,1]];
    const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
    const sub = (a,b) => a.map((x,i)=>x-b[i]);
    const add = (a,b,t=1) => a.map((x,i)=>x+b[i]*t);
    const cross = (a,b) => [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
    const unit = a => {const n=Math.hypot(...a); return a.map(x=>x/n);};
    const clamp = (x,lo,hi) => Math.min(hi,Math.max(lo,x));
    const format = x => Number(x.toPrecision(7)).toString();
    const vector = a => a?.length===3 && a.every(Number.isFinite);
    const stops = [[68,1,84],[59,82,139],[33,145,140],[94,201,98],[253,231,37]];
    const gradient="linear-gradient(90deg,"+stops.map(v=>"rgb("+v.join(",")+")").join(",")+")";

    let config, bounds, center, span, depth, faces, edges, axis=2;
    let sources=[], active, groups=[], drag, frame, camera, zoom, pan, yaw, pitch;
    let field, timer, generation=0, loading=false, pending=false;
    const dims = () => [0,1,2].filter(i=>i!==axis);
    function schedule() {
        if (!frame) frame = requestAnimationFrame(draw);
    }

    // Keep patch borders, creases and view-dependent silhouettes in 3D.
    function prepare(geometry) {
        faces = [];
        const sides = new Map();
        for (const {name,triangles:t} of geometry) {
            for (let i=0;i<t.length;i+=9) {
                const v = [0,3,6].map(k=>t.slice(i+k,i+k+3));
                const n = unit(cross(sub(v[1],v[0]),sub(v[2],v[0])));
                if (!vector(n)) continue;
                const face = {v,n,name};
                faces.push(face);
                for (let j=0;j<3;j++) {
                    const a=v[j], b=v[(j+1)%3], key=[a.join(","),b.join(",")].sort().join(";");
                    const edge=sides.get(key);
                    if (!edge) sides.set(key,{a,b,first:face});
                    else if (edge.first.name===name && dot(n,edge.first.n)>.95) edge.other=face;
                }
            }
        }
        edges = [...sides.values()];
    }

    // Raster rows run from the lowest world coordinate up, unlike canvas rows.
    function raster(data) {
        const {width,height,values,time} = data;
        const image=document.createElement("canvas");
        image.width=width;
        image.height=height;
        const pixels=image.getContext("2d"), rgba=pixels.createImageData(width,height);
        let max=-Infinity, min=Infinity;
        for (const value of values) if (Number.isFinite(value)) {
            max=Math.max(max,value);
            min=Math.min(min,value);
        }
        if (max<min) {
            ui.status.textContent="断面に流速データがありません。";
            return;
        }
        values.forEach((v,i)=>{
            if (!Number.isFinite(v)) return;
            const t=max===min ? 2 : 4*(v-min)/(max-min), k=Math.min(3,Math.floor(t));
            const offset=((height-1-Math.floor(i/width))*width+i%width)*4;
            for (let d=0;d<3;d++) rgba.data[offset+d]=stops[k][d]+(stops[k+1][d]-stops[k][d])*(t-k);
            rgba.data[offset+3]=255;
        });
        pixels.putImageData(rgba,0,0);
        ui.ramp.hidden=false;
        ui.ramp.querySelector("i").style.background=min===max ? "rgb("+stops[2].join(",")+")" : gradient;
        ui.max.hidden=min===max;
        ui.min.textContent=format(min);
        ui.max.textContent=format(max);
        ui.time.textContent=(data.steady?"定常場・反復 "+format(time):format(time)+" s")+"　断面ごとの尺度";
        field={image,values,width,height};
    }

    // A slider drag queues at most one follow-up slice, even for large cases.
    async function loadSpeed() {
        if (loading) {pending=true; return;}
        const id=generation;
        loading=true;
        try {
            const data=await api("slice",{...config,axis,position:depth[axis]});
            if (id!==generation) return;
            ui.status.textContent="";
            raster(data);
            schedule();
        } catch (exc) {
            if (id===generation) {
                ui.status.textContent="取得失敗。再度チェックすると再試行します。";
                onError(exc.message);
            }
        } finally {
            loading=false;
            if (pending) {pending=false; loadSpeed();}
        }
    }
    function refreshSpeed() {
        generation++;
        clearTimeout(timer);
        pending=false;
        field=null;
        ui.ramp.hidden=true;
        const show=bounds && axis>=0 && ui.speed.checked;
        ui.status.textContent=show ? "流速を取得しています…" : "";
        if (show) timer=setTimeout(loadSpeed,260);
        schedule();
    }
    function updateInfo() {
        const src=sources[active];
        const message=axis<0 ? "表面をクリックして指定。ドラッグで回転、Shift＋ドラッグで移動。外形は簡略表示です。"
            : "断面をクリックして指定。ドラッグで移動。外形は簡略断面、投入形状と投入点は全域の投影です。";
        ui.help.textContent=message+" ホイールで拡大・縮小。";
        ui.cursor.textContent=!bounds ? "ケースの形状を読み込むと位置を指定できます。" :
            src?.shape==="inlet" ? "図をクリックすると点投入に切り替わります。" :
            axis<0 ? "表面をクリックすると指定座標を表示します。" : "ポインターを合わせると座標を表示します。";
    }
    function changeDepth(value) {
        depth[axis]=clamp(value,bounds[2*axis],bounds[2*axis+1]);
        ui.depth.value=depth[axis];
        ui.slider.value=span[axis] ? 1000*(depth[axis]-bounds[2*axis])/span[axis] : 500;
        ui.slider.setAttribute("aria-valuetext",format(depth[axis])+" m");
        ui.warning.textContent="";
        updateInfo();
        refreshSpeed();
    }
    function view() {
        zoom=1;
        pan=[0,0];
        yaw=.58;
        pitch=.4;
        schedule();
    }
    function plane(value) {
        axis=value;
        for (const b of buttons) b.setAttribute("aria-pressed",String(Number(b.dataset.axis)===axis));
        ui.slice.hidden=ui.flow.hidden=axis<0;
        ui.surface.hidden=axis>=0;
        ui.offset.disabled=axis>=0 || !bounds;
        ui.depth.disabled=axis<0 || !bounds;
        ui.warning.textContent="";
        view();
        if (axis>=0) {
            ui.plane.textContent="断面位置 "+"XYZ"[axis]+" [m]";
            if (bounds) {
                ui.depth.min=bounds[axis*2];
                ui.depth.max=bounds[axis*2+1];
                return changeDepth(depth[axis]);
            }
        }
        updateInfo();
        refreshSpeed();
    }

    function project(p) {
        const {x,y,s,r,u}=camera, dx=p[0]-center[0], dy=p[1]-center[1], dz=p[2]-center[2];
        return [x+s*(dx*r[0]+dy*r[1]+dz*r[2]),y-s*(dx*u[0]+dy*u[1]+dz*u[2])];
    }
    function drawGeometry(tone) {
        const {x,y,s,front}=camera;
        if (axis>=0) {
            const [i,j]=dims();
            if (field) {
                ctx.imageSmoothingEnabled=false;
                ctx.drawImage(field.image,x-span[i]*s/2,y-span[j]*s/2,span[i]*s,span[j]*s);
            }
            // Cut each boundary triangle at the selected physical depth.
            const z=depth[axis];
            ctx.beginPath();
            for (const {v} of faces) {
                let started=false;
                for (let k=0;k<3;k++) {
                    const a=v[k], b=v[(k+1)%3];
                    if (a[axis]===b[axis] || z<Math.min(a[axis],b[axis]) || z>Math.max(a[axis],b[axis])) continue;
                    const p=project(add(a,sub(b,a),(z-a[axis])/(b[axis]-a[axis])));
                    if (started) ctx.lineTo(...p);
                    else ctx.moveTo(...p);
                    started=true;
                }
            }
        } else {
            const inlet=sources[active]?.shape==="inlet" && sources[active].inlet;
            ctx.beginPath();
            for (const f of faces) {
                f.front=dot(f.n,front)>0;
                if (!f.front) continue;
                ctx.moveTo(...project(f.v[0]));
                ctx.lineTo(...project(f.v[1]));
                ctx.lineTo(...project(f.v[2]));
            }
            ctx.fillStyle=tone("surface");
            ctx.fill();
            if (inlet) {
                ctx.beginPath();
                for (const f of faces) if (f.name===inlet) {
                    ctx.moveTo(...project(f.v[0]));
                    ctx.lineTo(...project(f.v[1]));
                    ctx.lineTo(...project(f.v[2]));
                }
                ctx.fillStyle=tone("accent");
                ctx.globalAlpha=.55;
                ctx.fill();
                ctx.globalAlpha=1;
            }
            ctx.beginPath();
            for (const e of edges) if (!e.other || e.first.front!==e.other.front) {
                ctx.moveTo(...project(e.a));
                ctx.lineTo(...project(e.b));
            }
        }
        ctx.strokeStyle=tone("outline");
        ctx.lineWidth=1.3;
        ctx.stroke();
    }

    // The in-plane basis must match the sampler, including tie breaks for axis normals.
    function drawSource(src,index,tone) {
        const {shape,center:c,end,normal,radius,width,height,angle=0}=src;
        if (shape==="inlet" || !vector(c)) return;
        const selected=index===active;
        ctx.save();
        ctx.strokeStyle=selected ? tone("wall") : tone("ink");
        ctx.fillStyle=ctx.strokeStyle;
        ctx.lineWidth=selected ? 2.5 : 1.5;
        if (!selected) ctx.setLineDash([5,3]);
        ctx.beginPath();
        if (shape==="line" && vector(end)) {
            ctx.moveTo(...project(c));
            ctx.lineTo(...project(end));
        } else if (shape==="box" && vector(end)) {
            for (let mask=0;mask<8;mask++) {
                const vertex=c.map((v,i)=>(mask>>i)&1 ? end[i] : v);
                for (let j=0;j<3;j++) if (!((mask>>j)&1)) {
                    ctx.moveTo(...project(vertex));
                    ctx.lineTo(...project(vertex.map((v,i)=>j===i ? end[j] : v)));
                }
            }
        } else if (["sphere","shell"].includes(shape) && radius>0) {
            ctx.arc(...project(c),camera.s*radius,0,Math.PI*2);
        } else if (vector(normal) && Math.hypot(...normal)>0) {
            const n=unit(normal), abs=n.map(Math.abs), e=eye[abs.indexOf(Math.min(...abs))];
            const u=unit(add(e,n,-dot(e,n))), v=cross(n,u);
            const point=(x,y)=>project(add(add(c,u,x),v,y));
            if (shape==="rectangle" && width>0 && height>0) {
                const a=angle*Math.PI/180, co=Math.cos(a), si=Math.sin(a);
                for (const [i,j] of [[-1,-1],[1,-1],[1,1],[-1,1]]) {
                    const x=width*i/2, y=height*j/2;
                    ctx.lineTo(...point(x*co-y*si,x*si+y*co));
                }
                ctx.closePath();
            } else if (["ring","disk"].includes(shape) && radius>0) {
                for (let k=0;k<96;k++) {
                    const t=k*Math.PI/48;
                    ctx.lineTo(...point(radius*Math.cos(t),radius*Math.sin(t)));
                }
                ctx.closePath();
            }
        }
        if (["disk","sphere","rectangle"].includes(shape)) {
            ctx.globalAlpha=.16;
            ctx.fill();
            ctx.globalAlpha=1;
        }
        ctx.stroke();
        ctx.setLineDash([]);
        const [x,y]=project(c);
        ctx.beginPath();
        ctx.arc(x,y,5,0,Math.PI*2);
        ctx.fill();
        ctx.strokeStyle=tone("panel");
        ctx.lineWidth=2;
        ctx.stroke();
        ctx.strokeText(String(index+1),x+12,y-10);
        ctx.fillText(String(index+1),x+12,y-10);
        ctx.restore();
    }

    function draw() {
        frame=null;
        const w=canvas.clientWidth,h=canvas.clientHeight,dpr=window.devicePixelRatio || 1;
        if (!w || !h) return;
        canvas.width=Math.round(w*dpr);
        canvas.height=Math.round(h*dpr);
        if (!bounds) return;
        ctx.scale(dpr,dpr);
        const style=getComputedStyle(root), tone=name=>style.getPropertyValue("--"+name).trim();
        ctx.font="bold "+style.fontSize+" system-ui";
        ctx.textAlign="center";
        ctx.textBaseline="middle";
        const [i,j]=dims(), ca=Math.cos(yaw), sa=Math.sin(yaw), cb=Math.cos(pitch), sb=Math.sin(pitch);
        const r=axis<0 ? [ca,sa,0] : eye[i], u=axis<0 ? [-sa*sb,ca*sb,cb] : eye[j];
        const size=Math.hypot(...span) || 1;
        const fit=axis<0 ? Math.min(w-32,h-48)/size : Math.min((w-48)/span[i],(h-64)/span[j]);
        const s=Math.max(1e-12,fit*zoom);
        camera={x:w/2+pan[0],y:h/2+pan[1],r,u,front:cross(r,u),s};
        drawGeometry(tone);
        for (let k=0;k<sources.length;k++) if (k!==active) drawSource(sources[k],k,tone);
        if (sources[active]) drawSource(sources[active],active,tone);
        for (const invalid of [false,true]) {
            ctx.strokeStyle=invalid ? "#fff" : tone("ink");
            ctx.fillStyle=invalid ? "#c7242e" : tone("panel");
            ctx.lineWidth=1;
            for (const {points} of groups) {
                for (let k=0;k<points.length;k+=4) {
                    if (Boolean(points[k+3])!==invalid) continue;
                    const [x,y]=project(points.slice(k,k+3));
                    ctx.beginPath();
                    if (invalid) ctx.rect(x-3,y-3,6,6);
                    else ctx.arc(x,y,2,0,Math.PI*2);
                    ctx.fill();
                    ctx.stroke();
                }
            }
        }
        ctx.lineWidth=2;
        for (let k=0;k<3;k++) if (axis!==k) {
            ctx.strokeStyle=ctx.fillStyle=tone(["axis-x","axis-y","accent"][k]);
            ctx.beginPath();
            ctx.moveTo(42,h-42);
            ctx.lineTo(42+22*r[k],h-42-22*u[k]);
            ctx.stroke();
            ctx.fillText("XYZ"[k],42+33*r[k],h-42-33*u[k]);
        }
        const target=Math.min(w*.22,96)/s, base=10**Math.floor(Math.log10(target));
        const scale=base*(target/base>=5 ? 5 : target/base>=2 ? 2 : 1);
        ctx.strokeStyle=ctx.fillStyle=tone("ink");
        ctx.beginPath();
        ctx.moveTo(w-14-s*scale,h-16);
        ctx.lineTo(w-14-s*scale,h-10);
        ctx.lineTo(w-14,h-10);
        ctx.lineTo(w-14,h-16);
        ctx.stroke();
        ctx.textAlign="right";
        ctx.fillText(format(scale)+" m",w-14,h-25);
    }

    // Ray through the pointer in metres. Pick the nearest visible triangle.
    function pick(x,y,commit) {
        if (!camera || !bounds) return;
        const {r,u,front,s}=camera;
        const p=add(add(center,r,(x-camera.x)/s),u,(camera.y-y)/s);
        let suffix="";
        if (axis<0) {
            if (!commit) return;
            if (!Number.isFinite(ui.offset.valueAsNumber)) {
                ui.warning.textContent="表面からの距離を入力してください。";
                return;
            }
            let hit, distance=-Infinity;
            for (const f of faces) {
                const d=dot(f.n,front);
                if (Math.abs(d)<1e-10) continue;
                const t=dot(sub(f.v[0],p),f.n)/d;
                if (t<=distance) continue;
                const q=add(p,front,t);
                if (f.v.every((a,i)=>dot(cross(sub(f.v[(i+1)%3],a),sub(q,a)),f.n)>=0)) {
                    hit=f;
                    distance=t;
                }
            }
            if (!hit) {
                ui.warning.textContent="装置の表面をクリックしてください。";
                return;
            }
            const offset=ui.offset.valueAsNumber*.001;
            const point=add(add(p,front,distance),hit.n,-Math.sign(dot(front,hit.n))*offset);
            p.splice(0,3,...point);
            suffix="　"+hit.name;
        } else {
            p[axis]=depth[axis];
            if (field) {
                const [i,j]=dims(), {width,height,values}=field;
                const col=Math.floor((p[i]-bounds[2*i])*width/span[i]);
                const row=Math.floor((p[j]-bounds[2*j])*height/span[j]);
                const value=col>=0 && col<width && row>=0 && row<height ? values[row*width+col] : null;
                suffix=Number.isFinite(value) ? "　|U| ≈ "+format(value)+" m/s" : "　流速データなし";
            }
        }
        const readout="("+p.map(format).join(", ")+") m"+suffix;
        if (commit) {
            ui.warning.textContent="";
            onPick(p);
        }
        ui.cursor.textContent=readout;
    }

    function move(dx,dy,shift) {
        if (axis>=0 || shift) {
            pan[0]+=dx;
            pan[1]+=dy;
        } else {
            yaw-=dx*.01;
            pitch=clamp(pitch+dy*.01,-Math.PI/2,Math.PI/2);
        }
        schedule();
    }
    function magnify(factor) {
        zoom=clamp(zoom*factor,.1,200);
        schedule();
    }
    canvas.onpointerdown=e=>{
        if (!bounds || e.button!==0 || !e.isPrimary) return;
        canvas.setPointerCapture(e.pointerId);
        drag={x:e.clientX,y:e.clientY};
    };
    canvas.onpointermove=e=>{
        if (!e.isPrimary) return;
        if (!drag) return pick(e.offsetX,e.offsetY,false);
        const dx=e.clientX-drag.x, dy=e.clientY-drag.y;
        if (drag.moved || Math.hypot(dx,dy)>=4) {
            drag={x:e.clientX,y:e.clientY,moved:true};
            move(dx,dy,e.shiftKey);
        }
    };
    canvas.onpointerup=e=>{
        if (e.isPrimary && drag && !drag.moved) pick(e.offsetX,e.offsetY,true);
        drag=null;
    };
    canvas.onlostpointercapture=()=>{drag=null;};
    canvas.addEventListener("wheel",e=>{
        if (!bounds) return;
        e.preventDefault();
        magnify(Math.exp(-clamp(e.deltaY,-200,200)*.0015));
    },{passive:false});
    canvas.onkeydown=e=>{
        const arrows={ArrowLeft:[-12,0],ArrowRight:[12,0],ArrowUp:[0,-12],ArrowDown:[0,12]};
        if (Object.hasOwn(arrows,e.key)) move(...arrows[e.key],e.shiftKey);
        else if (e.key==="Home") view();
        else if (e.key==="+" || e.key==="=") magnify(1.25);
        else if (e.key==="-") magnify(.8);
        else return;
        e.preventDefault();
    };
    for (const b of buttons) b.onclick=()=>plane(Number(b.dataset.axis));
    ui.reset.onclick=view;
    ui.in.onclick=()=>magnify(1.25);
    ui.out.onclick=()=>magnify(.8);
    ui.speed.onchange=refreshSpeed;
    ui.slider.oninput=()=>changeDepth(bounds[axis*2]+span[axis]*Number(ui.slider.value)/1000);
    ui.depth.onchange=()=>{
        if (!ui.depth.value || !ui.depth.validity.valid) {
            ui.warning.textContent="断面位置は "+ui.depth.min+" ～ "+ui.depth.max+" m の範囲で指定してください。";
        } else changeDepth(ui.depth.valueAsNumber);
    };
    for (const input of [ui.depth,ui.offset]) {
        input.onkeydown=e=>{if(e.key==="Enter") {e.preventDefault(); input.blur();}};
    }
    function centerOn(p) {
        if (!bounds || !vector(p)) return;
        if (axis<0) plane(2);
        changeDepth(p[axis]);
        if (depth[axis]!==p[axis]) ui.warning.textContent="指定位置が装置の範囲外のため、端の断面を表示しています。";
    }
    function reset() {
        config=bounds=faces=edges=camera=null;
        groups=[];
        ui.key.hidden=true;
        ui.speed.checked=false;
        ui.depth.value="";
        ui.slider.value=500;
        for (const el of [ui.depth,ui.slider,ui.speed]) el.disabled=true;
        canvas.setAttribute("aria-disabled","true");
        plane(2);
    }
    new ResizeObserver(schedule).observe(canvas);
    reset();
    return {
        async load(options) {
            reset();
            config=options;
            const data=await api("placement",options);
            if (config!==options) return;
            bounds=data.bounds;
            center=[0,1,2].map(i=>(bounds[2*i]+bounds[2*i+1])/2);
            span=[0,1,2].map(i=>bounds[2*i+1]-bounds[2*i]);
            depth=center.slice();
            prepare(data.geometry);
            for (const el of [ui.depth,ui.slider,ui.speed]) el.disabled=false;
            canvas.setAttribute("aria-disabled","false");
            plane(2);
            return data;
        },
        setSources(list,index) {
            sources=list;
            active=index;
            updateInfo();
            schedule();
        },
        setPreview(list) {
            groups=list;
            ui.key.hidden=!list.length;
            schedule();
        },
        reset,centerOn,resize:schedule
    };
};
