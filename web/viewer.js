// Orthographic view of the saved boundary, particle positions and optional paths.
window.createViewer = function createViewer(container, loadTrails) {
    const root = document.createElement("div");
    root.className = "drop-view";
    root.innerHTML = `
      <div class="dv-row">
        <label>状態<select data-el="status">
          <option value="both">浮遊・壁面付着</option><option value="air">浮遊</option>
          <option value="wall">壁面付着</option>
        </select></label>
        <label>表示量<select data-el="mode">
          <option value="diameter">粒径</option><option value="age">滞留時間</option>
          <option value="count">区画別の液滴数</option><option value="mass">区画別の質量</option>
        </select></label>
        <label data-el="gridControl" hidden>最長辺の分割数<select data-el="grid">
          <option>10</option><option selected>20</option><option>40</option><option>80</option>
        </select></label>
        <div class="dv-camera">
          <button type="button" data-el="xy">XY</button>
          <button type="button" data-el="xz">XZ</button>
          <button type="button" data-el="yz">YZ</button>
          <button type="button" data-el="out" aria-label="縮小">−</button>
          <button type="button" data-el="in" aria-label="拡大">＋</button>
          <button type="button" data-el="reset">視点を戻す</button>
          <button type="button" id="movie" disabled>動画を保存</button>
        </div>
      </div>
      <details>
        <summary>断面・装置外形・粒子の軌跡</summary>
        <div class="dv-row">
          <label>断面<select data-el="slice">
            <option value="-1">全域</option><option value="0">X 一定</option>
            <option value="1">Y 一定</option><option value="2">Z 一定</option>
          </select></label>
          <label><input type="checkbox" data-el="surface" checked>装置外形</label>
          <label><input type="checkbox" data-el="trails">粒子の軌跡</label>
          <label data-el="lengthControl" hidden>表示期間<select data-el="length">
            <option value="0">最初から</option><option value="10">直近10区間</option>
            <option value="50">直近50区間</option>
          </select></label>
        </div>
        <div data-el="sliceControls" class="dv-row" hidden>
          <label>断面位置<input type="range" data-el="position" min="0" max="1000" value="500"></label>
          <label>厚さ<input type="range" data-el="width" min="1" max="1000" value="100"></label>
        </div>
      </details>
      <div data-el="legend" class="dv-row" aria-label="凡例"></div>
      <div class="dv-canvas">
        <canvas tabindex="0" aria-label="液滴の空間分布。矢印キーで回転、Shiftと矢印キーで移動、＋と−で拡大縮小、Homeで視点を戻します。"></canvas>
        <div class="dv-tip" role="tooltip" hidden></div>
      </div>
      <div data-el="stats"></div>
      <div data-el="trailInfo" class="dv-info" role="status" hidden></div>
      <div data-el="note" class="dv-info"></div>
      <div class="dv-info">平行投影　ドラッグで回転、Shift＋ドラッグで移動、ホイールで拡大・縮小。記号にカーソルを合わせると詳細を表示します。</div>`;
    container.replaceChildren(root);
    const ui = Object.fromEntries([...root.querySelectorAll("[data-el]")].map(el => [el.dataset.el, el]));
    const canvas = root.querySelector("canvas");
    const ctx = canvas.getContext("2d");
    const tip = root.querySelector(".dv-tip");
    const format = n => Number.isSafeInteger(n) ? String(n) : Number(n.toPrecision(7)).toString();
    const clamp = (n, a, b) => Math.max(a, Math.min(b, n));
    const stops = [[68,1,84], [59,82,139], [33,145,140], [94,201,98], [253,231,37]];
    const colors = Array.from({length: 257}, (_, k) => {
        const i = Math.min(3, Math.floor(k/64));
        const rgb = stops[i].map((v,j) => Math.round(v + (k/64 - i)*(stops[i+1][j]-v)));
        return "rgb(" + rgb.join(",") + ")";
    });
    let summary, geometry, points, time, group, center, span, min, max, size;
    let vertices, faces, edges, markers = [];
    let yaw, pitch, zoom, panX, panY, drag, requested;
    let frameIndex, trails, section, trailColors;

    function syncTrails() {
        const bins = ["count","mass"].includes(ui.mode.value);
        ui.trails.disabled = bins || summary.times.length < 2;
        const show = ui.trails.checked && !ui.trails.disabled;
        ui.lengthControl.hidden = !show;
        ui.trailInfo.hidden = !ui.trails.checked && !ui.trails.disabled;
        if (!show) {
            trails = null;
            ui.trailInfo.textContent = bins ? "軌跡は「粒径」または「滞留時間」で表示できます。" :
                "軌跡には2時刻以上の位置データが必要です。";
            return;
        }
        if (trails) return;
        ui.trailInfo.textContent = "軌跡を読み込んでいます…";
        const request = trails = {};
        request.ready = loadTrails(group).then(data => {
            if (trails !== request) return;
            const paths = summary.groups.map(() => new Map());
            // IDs are unique only within a diameter group. Each list holds offsets into data.
            for (let j = 1; j < data.length; j += 6) {
                const map = paths[data[j+3]], id = data[j+4];
                if (!map.has(id)) map.set(id, []);
                map.get(id).push(j);
            }
            Object.assign(request, {data, paths});
            schedule();
        }).catch(exc => {
            if (trails !== request) return;
            ui.trailInfo.textContent = "軌跡を読み込めません。再試行するには一度オフにしてください。" + exc.message;
        });
    }

    // Deduplicate boundary vertices and edges once. Only draw creases, patch
    // borders and view-dependent silhouettes, not the triangulation.
    function prepareSurface() {
        vertices = [];
        faces = [];
        const ids = new Map(), sides = new Map();
        min = [Infinity, Infinity, Infinity];
        max = [-Infinity, -Infinity, -Infinity];
        for (const patch of geometry) {
            const t = patch.triangles;
            for (let j = 0; j < t.length; j += 9) {
                const face = [];
                for (let k = j; k < j+9; k += 3) {
                    const v = [t[k], t[k+1], t[k+2]], key = v.join(",");
                    if (!ids.has(key)) {
                        ids.set(key, vertices.length);
                        vertices.push({v});
                        for (let d = 0; d < 3; d++) {
                            min[d] = Math.min(min[d], v[d]);
                            max[d] = Math.max(max[d], v[d]);
                        }
                    }
                    face.push(ids.get(key));
                }
                const [a,b,c] = face.map(i => vertices[i]);
                const u = b.v.map((v,i) => v-a.v[i]), v = c.v.map((v,i) => v-a.v[i]);
                const n = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]];
                const len = Math.hypot(...n);
                if (!len) continue;
                const tri = {a,b,c, normal:n.map(x => x/len), patch:patch.name};
                faces.push(tri);
                for (let k = 0; k < 3; k++) {
                    const x = face[k], y = face[(k+1)%3], key = Math.min(x,y)+":"+Math.max(x,y);
                    const edge = sides.get(key);
                    if (!edge) sides.set(key, {a:vertices[x], b:vertices[y], first:tri});
                    else {
                        edge.other = tri;
                        edge.crease = edge.first.patch !== tri.patch ||
                            edge.first.normal.reduce((s,v,i) => s+v*tri.normal[i],0) < .95;
                    }
                }
            }
        }
        edges = [...sides.values()];
        if (!vertices.length) {min = [0,0,0]; max = [1,1,1];}
        // Use the original extent for spatial bins even if decimation removed extrema.
        if (summary.bounds?.length === 6) {
            min = [summary.bounds[0], summary.bounds[2], summary.bounds[4]];
            max = [summary.bounds[1], summary.bounds[3], summary.bounds[5]];
        }
        center = min.map((v,i) => (v+max[i])/2);
        span = min.map((v,i) => max[i]-v);
        size = Math.hypot(...span) || 1;
    }

    function buildMarkers() {
        const mode = ui.mode.value, state = ui.status.value;
        const bins = mode === "count" || mode === "mass";
        const step = (Math.max(...span) || 1) / Number(ui.grid.value);
        const cells = new Map();
        const axis = Number(ui.slice.value);
        ui.sliceControls.hidden = axis < 0;
        ui.gridControl.hidden = !bins;
        let lo, hi, range;
        if (axis >= 0) {
            const position = min[axis] + span[axis]*ui.position.value/1000;
            const half = span[axis]*ui.width.value/2000;
            lo = Math.max(min[axis], position-half);
            hi = Math.min(max[axis], position+half);
            range = `${format(lo)} m ≤ ${"XYZ"[axis]} ≤ ${format(hi)} m${ui.surface.checked ? "（外形は全域）" : ""}`;
            ui.position.setAttribute("aria-valuetext",format(position)+" m");
            ui.width.setAttribute("aria-valuetext",format(2*half)+" m");
        }
        markers = [];
        section = {axis, lo, hi};
        syncTrails();
        let count = 0, mass = 0, tracked = 0, peak = 0;
        // The binary frame contains x,y,z,release time,group,id,deposition time.
        for (let j = 0; j < points.length; j += 7) {
            const index = points[j+4], deposit = points[j+6], wall = Number.isFinite(deposit);
            if ((group >= 0 && index !== group) || (state === "air" && wall) || (state === "wall" && !wall)) continue;
            if (axis >= 0 && (points[j+axis] < lo || points[j+axis] > hi)) continue;
            const g = summary.groups[index], mg = g.mass_kg*1e6;
            tracked++;
            count += g.weight;
            mass += mg;
            const v = [points[j], points[j+1], points[j+2]];
            if (!bins) {
                const age = (wall ? deposit : time) - points[j+3];
                markers.push({v, index, j, wall, age, value:mode === "age" ? age : g.diameter_um});
            } else {
                const cell = v.map((x,d) => clamp(Math.floor((x-min[d])/step), 0, Math.max(0,Math.ceil(span[d]/step)-1)));
                const key = cell.join(",");
                if (!cells.has(key)) {
                    const lower = cell.map((i,d) => Math.max(min[d]+i*step, axis === d ? lo : -Infinity));
                    const upper = cell.map((i,d) => Math.min(min[d]+(i+1)*step, max[d], axis === d ? hi : Infinity));
                    cells.set(key, {v:lower.map((x,d) => (x+upper[d])/2), lower, upper, count:0, mass:0, tracked:0});
                }
                const item = cells.get(key);
                item.count += g.weight;
                item.mass += mg;
                item.tracked++;
                item.value = item[mode];
                peak = Math.max(peak, item.value);
            }
        }
        if (bins) markers = [...cells.values()];
        const diameters = summary.groups.map(g => g.diameter_um);
        const low = mode === "diameter" ? Math.min(...diameters) : 0;
        const high = mode === "diameter" ? Math.max(...diameters) : bins ? peak : summary.times.at(-1) - summary.start;
        function color(v) {
            // Use the same diameter scale across frames and selections, including trails.
            const ratio = low === high ? .5 : mode === "diameter" && low > 0
                ? Math.log(v/low)/Math.log(high/low) : clamp((v-low)/(high-low),0,1);
            return colors[Math.round(256*ratio)];
        }
        trailColors = diameters.map(d => mode === "diameter" ? color(d) : null);
        for (const m of markers) m.color = mode === "diameter" ? trailColors[m.index] : color(m.value);
        ui.legend.replaceChildren();
        if (mode === "diameter") {
            if (low > 0 && high > low) ui.legend.append("粒径（対数配色）");
            for (const diameter of [...new Set(diameters)].sort((a,b) => a-b)) {
                const label = document.createElement("span");
                label.className = "dv-key";
                const swatch = document.createElement("i");
                swatch.style.background = color(diameter);
                label.append(swatch, diameter+" µm");
                ui.legend.append(label);
            }
        } else if (bins && !markers.length) {
            ui.legend.append("該当する区画がありません");
        } else {
            const scale = document.createElement("span");
            scale.className = "dv-scale";
            scale.style.background = "linear-gradient(90deg,"+stops.map(v => "rgb("+v.join(",")+")").join(",")+")";
            const unit = {count:"個 / 区画", mass:"mg / 区画", age:"s"}[mode];
            const ramp = document.createElement("span");
            ramp.className = "dv-key";
            ramp.append("0", scale, format(high)+" "+unit);
            ui.legend.append(ramp);
            if (bins) ui.legend.append("表示範囲ごとの尺度");
        }
        if (!bins) ui.legend.append("● 浮遊　■ 壁面付着");
        if (axis >= 0 || !ui.surface.checked) {
            const region = document.createElement("span");
            region.textContent = [range, ui.surface.checked ? "" : "外形なし"].filter(Boolean).join("　");
            ui.legend.append(region);
        }
        ui.stats.textContent = `${format(time)} s　表示中の追跡粒子 ${tracked.toLocaleString("ja-JP")} 点　液滴換算 ${format(count)} 個　質量 ${format(mass)} mg`;
        ui.note.textContent = bins ? `一辺 ${format(step)} m の区画ごとに集計し、中心に表示します。端部と断面では区画を切り詰めます。` :
            "記号の大きさは実際の粒径と無関係です。" + (mode === "age" ? "滞留時間は投入から現在または壁面付着までの時間です。" : "");
        schedule();
    }

    function schedule() {
        tip.hidden = true;
        if (!requested) requested = requestAnimationFrame(draw);
    }

    function drawTrails(project, lineColor) {
        if (!trails?.paths) return 0;
        const {data, paths} = trails, {axis, lo, hi} = section;
        const length = Number(ui.length.value), first = length ? Math.max(0, frameIndex-length) : 0;
        const state = ui.status.value;
        // In the combined view keep the last recorded paths even after particles leave.
        const visible = state === "both" ? null : summary.groups.map(() => new Set());
        if (visible) {
            for (let j = 0; j < points.length; j += 7) {
                if (Number.isFinite(points[j+6]) === (state === "wall")) visible[points[j+4]].add(points[j+5]);
            }
        }
        let drawn = 0;
        const a = {}, b = {};
        ctx.save();
        ctx.lineWidth = 1.4;
        ctx.globalAlpha = .68;
        for (let i = 0; i < paths.length; i++) {
            ctx.strokeStyle = trailColors[i] || lineColor;
            ctx.beginPath();
            for (const [id, offsets] of paths[i]) {
                if (visible && !visible[i].has(id)) continue;
                let started = false;
                for (let k = 1; k < offsets.length; k++) {
                    const p = offsets[k-1], q = offsets[k];
                    if (data[q+5] > frameIndex) break;
                    if (data[p+5] < first || data[q+5] !== data[p+5]+1) continue;
                    // Clip in physical coordinates before projecting the segment onto the canvas.
                    let start = 0, end = 1;
                    if (axis >= 0) {
                        const x = data[p+axis], y = data[q+axis];
                        if (Math.max(x,y) < lo || Math.min(x,y) > hi) continue;
                        if (x !== y) {
                            const u = (lo-x)/(y-x), v = (hi-x)/(y-x);
                            start = Math.max(0,Math.min(u,v));
                            end = Math.min(1,Math.max(u,v));
                        }
                    }
                    project(a,data,p);
                    project(b,data,q);
                    const dx = b.x-a.x, dy = b.y-a.y;
                    ctx.moveTo(a.x+start*dx,a.y+start*dy);
                    ctx.lineTo(a.x+end*dx,a.y+end*dy);
                    started = true;
                }
                if (started) drawn++;
            }
            ctx.stroke();
        }
        ctx.restore();
        const sample = data[0] > 1 ? `（粒径ごとにIDを${data[0]}刻みで抽出）` : "";
        const color = ui.mode.value === "age" ? "青線" : "粒径別の線";
        ui.trailInfo.textContent = `${color}　${drawn} 本${sample}　${format(summary.times[first])} ～ ${format(time)} s。` +
            "保存位置を直線で結びます。" + (visible ? "" : "追跡終了後も最後の保存位置まで表示します。") +
            (drawn ? "" : " 表示範囲内に連続した2時刻の位置がありません。");
        return drawn;
    }

    function draw() {
        requested = null;
        const w = canvas.clientWidth, h = canvas.clientHeight;
        if (!summary || !w || !h) return;
        const ratio = Math.min(window.devicePixelRatio || 1, 2);
        paint(w,h,ratio);
    }

    function paint(w,h,ratio) {
        canvas.width = Math.round(w*ratio);
        canvas.height = Math.round(h*ratio);
        ctx.setTransform(ratio,0,0,ratio,0,0);
        const ca = Math.cos(yaw), sa = Math.sin(yaw), cb = Math.cos(pitch), sb = Math.sin(pitch);
        const scale = Math.max(1, Math.min(w-36, h-36))*zoom/size;
        function project(p, v = p.v, j = 0) {
            const x = v[j]-center[0], y = v[j+1]-center[1], z = v[j+2]-center[2];
            const front = x*sa-y*ca;
            p.x = w/2+panX+scale*(x*ca+y*sa);
            p.y = h/2+panY+scale*(front*sb-z*cb);
            p.z = front*cb+z*sb;
        }
        const style = getComputedStyle(root);
        const tone = role => style.getPropertyValue("--"+role).trim();
        if (ui.surface.checked) {
            for (const p of vertices) project(p);
            ctx.fillStyle = tone("surface");
            for (const face of faces) {
                const {a,b,c} = face;
                face.front = (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x) < 0;
                if (!face.front) continue;
                ctx.beginPath();
                ctx.moveTo(a.x,a.y); ctx.lineTo(b.x,b.y); ctx.lineTo(c.x,c.y);
                ctx.fill();
            }
            ctx.beginPath();
            for (const {a,b,first,other,crease} of edges) {
                if (!other || crease || first.front !== other.front) {
                    ctx.moveTo(a.x,a.y); ctx.lineTo(b.x,b.y);
                }
            }
            ctx.strokeStyle = tone("outline");
            ctx.stroke();
        }
        const pathCount = drawTrails(project, tone("accent"));
        for (const p of markers) project(p);
        markers.sort((a,b) => a.z-b.z);
        ctx.strokeStyle = tone("ink");
        ctx.lineWidth = .7;
        const radius = markers.length > 5000 ? 2.2 : 3.6;
        for (const m of markers) {
            if (m.x < -8 || m.y < -8 || m.x > w+8 || m.y > h+8) continue;
            ctx.fillStyle = m.color;
            ctx.beginPath();
            if (m.tracked) ctx.rect(m.x-4,m.y-4,8,8);
            else if (m.wall) ctx.rect(m.x-radius,m.y-radius,2*radius,2*radius);
            else ctx.arc(m.x,m.y,radius,0,Math.PI*2);
            ctx.fill(); ctx.stroke();
        }
        ctx.font = "bold "+style.fontSize+" system-ui";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        if (!markers.length && !pathCount) {
            ctx.fillStyle = tone("ink");
            ctx.fillText("この条件に該当する粒子はありません",w/2,h/2);
        }
        // Same projection and physical scale on all three axes.
        ctx.lineWidth = 2;
        const axes = [[ca,sa*sb,tone("axis-x")], [sa,-ca*sb,tone("axis-y")], [0,-cb,tone("accent")]];
        axes.forEach(([x,y,color],i) => {
            ctx.fillStyle = ctx.strokeStyle = color;
            ctx.beginPath(); ctx.moveTo(55,h-54); ctx.lineTo(55+32*x,h-54+32*y);
            ctx.stroke();
            ctx.fillText("XYZ"[i],55+43*x,h-54+43*y);
        });
        const target = Math.min(100,w*.25)/scale;
        const base = 10**Math.floor(Math.log10(target));
        const length = base*(target/base >= 5 ? 5 : target/base >= 2 ? 2 : 1);
        ctx.fillStyle = ctx.strokeStyle = tone("ink");
        ctx.beginPath();
        ctx.moveTo(w-20-length*scale,h-26); ctx.lineTo(w-20-length*scale,h-20);
        ctx.lineTo(w-20,h-20); ctx.lineTo(w-20,h-26);
        ctx.stroke();
        ctx.textAlign = "right";
        ctx.fillText(format(length)+" m",w-20,h-38);
    }

    function inspect(x,y) {
        let nearest, distance = 9;
        for (const m of markers) {
            if (Math.abs(x-m.x) > distance) continue;
            const d = Math.hypot(x-m.x, y-m.y);
            if (d <= distance) {nearest = m; distance = d;}
        }
        tip.hidden = !nearest;
        if (!nearest) return;
        const m = nearest;
        if (m.tracked) {
            tip.textContent = `追跡粒子 ${m.tracked} 点　液滴換算 ${format(m.count)} 個\n質量 ${format(m.mass)} mg\n` +
                m.lower.map((v,i) => `${"XYZ"[i]}　${format(v)} ～ ${format(m.upper[i])} m`).join("\n");
        } else {
            const g = summary.groups[m.index];
            tip.textContent = `${groupLabel(summary,g)}　ID ${points[m.j+5]}　${m.wall ? "壁面付着" : "浮遊"}\n` +
                `投入 ${format(points[m.j+3])} s　滞留 ${format(m.age)} s\n` +
                `液滴換算 ${format(g.weight)} 個　質量 ${format(g.mass_kg*1e6)} mg\n` +
                `(x, y, z) = (${m.v.map(format).join(", ")}) m`;
        }
        tip.style.left = Math.max(0,Math.min(x+12,canvas.clientWidth-tip.offsetWidth-6))+"px";
        tip.style.top = (y+tip.offsetHeight+12 < canvas.clientHeight ? y+12 : Math.max(0,y-tip.offsetHeight-12))+"px";
    }

    function view(a = .58,b = .4) {
        yaw = a; pitch = b; zoom = 1; panX = panY = 0; schedule();
    }
    function magnify(factor) {
        zoom = clamp(zoom*factor,.15,100);
        schedule();
    }
    ui.xy.onclick = () => view(0,Math.PI/2);
    ui.yz.onclick = () => view(Math.PI/2,0);
    ui.xz.onclick = () => view(0,0);
    ui.reset.onclick = () => view();
    ui.in.onclick = () => magnify(1.25);
    ui.out.onclick = () => magnify(.8);
    for (const key of ["surface","mode","status","slice","position","width","grid","trails","length"]) {
        ui[key].oninput = () => {if (summary) buildMarkers();};
    }
    canvas.onpointerdown = e => {
        canvas.setPointerCapture(e.pointerId);
        drag = {x:e.clientX, y:e.clientY};
        tip.hidden = true;
    };
    canvas.onlostpointercapture = () => {drag = null;};
    canvas.onpointerleave = () => {tip.hidden = true;};
    function move(x,y,pan) {
        if (pan) {panX += x; panY += y;}
        else {yaw -= x*.01; pitch = clamp(pitch+y*.01,-Math.PI/2,Math.PI/2);}
        schedule();
    }
    canvas.onpointermove = e => {
        if (!drag) return inspect(e.offsetX,e.offsetY);
        move(e.clientX-drag.x,e.clientY-drag.y,e.shiftKey);
        drag = {x:e.clientX,y:e.clientY};
    };
    canvas.onclick = e => inspect(e.offsetX,e.offsetY);
    canvas.addEventListener("wheel", e => {
        e.preventDefault();
        magnify(Math.exp(-clamp(e.deltaY,-200,200)*.0015));
    }, {passive:false});
    canvas.onkeydown = e => {
        const arrows = {ArrowLeft:[-12,0],ArrowRight:[12,0],ArrowUp:[0,-12],ArrowDown:[0,12]};
        if (Object.hasOwn(arrows,e.key)) move(...arrows[e.key],e.shiftKey);
        else if (e.key === "Home") view();
        else if (e.key === "+" || e.key === "=") magnify(1.25);
        else if (e.key === "-") magnify(.8);
        else return;
        e.preventDefault();
    };
    new ResizeObserver(schedule).observe(canvas);
    return {
        async movieFrames(output, load, capture) {
            const result = summary, original = points, index = frameIndex, selection = group;
            const w = canvas.clientWidth, h = canvas.clientHeight;
            const ratio = Math.min(window.devicePixelRatio || 1, 2);
            // Keep the original projection even if the window is resized during export.
            output.width = 2*Math.ceil(w*ratio/2);
            output.height = 2*Math.ceil(h*ratio/2);
            const image = output.getContext("2d", {alpha:false});
            const style = getComputedStyle(root);
            await trails?.ready;
            if (trails && !trails.paths) throw Error("軌跡を読み込んでから動画を保存してください。");
            try {
                for (let i=0; i<result.times.length; i++) {
                    const data = await load(i,selection);
                    if (summary !== result) throw Error("表示結果が変わったため動画の保存を中止しました。");
                    this.update(result,geometry,data,i,selection);
                    paint(w,h,ratio);
                    image.fillStyle = style.getPropertyValue("--bg");
                    image.fillRect(0,0,output.width,output.height);
                    image.drawImage(canvas,0,0);
                    image.fillStyle = style.getPropertyValue("--ink");
                    image.font = "bold "+16*ratio+"px system-ui";
                    image.fillText(format(time)+" s",14*ratio,26*ratio);
                    await capture(i);
                }
            } finally {
                if (summary === result) this.update(result,geometry,original,index,selection);
            }
        },
        update(result, patches, frame, index, groupIndex = -1) {
            if (summary !== result || group !== Number(groupIndex)) trails = null;
            summary = result;
            points = frame;
            frameIndex = index;
            time = result.times[frameIndex];
            group = Number(groupIndex);
            if (geometry !== patches) {
                geometry = patches;
                prepareSurface();
                view();
            }
            buildMarkers();
        },
        resize:schedule
    };
};
