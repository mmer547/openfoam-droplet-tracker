// Inventory only. Opening this view never needs a position frame or a flow field.
(() => {
    const labels = ["累積投入", "空間内浮遊", "壁面付着", "その他境界", "追跡不能"];
    const colors = ["#40536c", "#166bc3", "#cc6817", "#6a788a", "#b32240",
                    "#008372", "#7952ad", "#ae3c80", "#847007", "#0188b3"];
    const color = i => colors[i] || `hsl(${(i * 137.508) % 360} 60% 38%)`;
    const escape = text => String(text).replaceAll("&", "&amp;").replaceAll("<", "&lt;")
                                      .replaceAll(">", "&gt;").replaceAll('"', "&quot;");
    const decimal = new Intl.NumberFormat("ja-JP", { maximumSignificantDigits: 7 });
    function format(x) {
        if (!Number.isFinite(x)) return "—";
        if (x !== 0 && (Math.abs(x) < 0.001 || Math.abs(x) >= 1e10)) return x.toExponential(4);
        return Number.isSafeInteger(x) ? x.toLocaleString("ja-JP") : decimal.format(x);
    }

    // CSV uses the unrounded data, independently of the current view.
    function download(summary) {
        const names = ["injected", "airborne", "deposited", "boundary", "outside",
                       ...summary.outlets.map(name => "outlet:" + name)];
        if (summary.version >= 2) names.push("inlet_escape");
        const header = ["time_s", "diameter_um", "drops_per_particle", "kg_per_particle",
                        ...names.flatMap(name => ["tracked", "drops", "kg"].map(u => name + "_" + u))];
        const lines = ["\uFEFF" + header.map(s => '"' + s.replaceAll('"', '""') + '"').join(",") + "\r\n"];
        summary.times.forEach((time, i) => {
            for (const g of summary.groups) {
                const row = [time, g.diameter_um, g.weight, g.mass_kg];
                for (const n of g.inventory[i]) row.push(n, n * g.weight, n * g.mass_kg);
                lines.push(row.map(Number).join(",") + "\r\n");
            }
        });
        const link = document.createElement("a");
        link.href = URL.createObjectURL(new Blob(lines, { type: "text/csv;charset=utf-8" }));
        link.download = "droplet-inventory.csv";
        link.click();
        setTimeout(() => URL.revokeObjectURL(link.href), 30000);
    }

    window.createAnalysis = container => {
        container.innerHTML = `
          <style>
            .da {color:#17202d;font-size:14px;font-variant-numeric:tabular-nums;min-width:0;container-type:inline-size}
            .da .da-line {display:flex;align-items:center;gap:8px 16px;flex-wrap:wrap}
            .da .da-controls {justify-content:space-between}
            .da .da-tabs {display:flex;gap:3px;flex-wrap:wrap}
            .da .da-tabs button {color:#44566d;background:#f2f5f9;border:1px solid transparent;padding:0 12px;font:inherit}
            .da .da-tabs [aria-pressed=true] {background:#0067c5;color:white;font-weight:600}
            .da button {cursor:pointer}
            .da button:focus-visible {outline:2px solid #0067c5;outline-offset:2px}
            .da .da-note,.da .da-scale {color:#566476;font-size:13px}
            .da .da-kpi {display:grid;grid-template-columns:repeat(4,minmax(0,1fr));margin:16px 0 8px;gap:12px}
            .da .da-kpi>div {padding-left:12px;border-left:3px solid var(--c);color:#40536c}
            .da .da-kpi strong {display:block;font-size:clamp(18px,2.2cqw,26px);line-height:1.45;color:#17202d;overflow-wrap:anywhere}
            .da .da-legend {margin:14px 0;gap:6px 16px;font-size:13px;overflow-wrap:anywhere}
            .da .da-key {display:inline-block;width:10px;height:10px;border-radius:2px;background:var(--c);margin-right:6px}
            .da .da-warning {color:#a32318;font-weight:600}
            .da .da-plots {display:grid;grid-template-columns:minmax(0,.9fr) minmax(0,1.1fr);gap:24px;margin:0 0 18px}
            .da .da-title {font-size:16px;font-weight:650;margin:0 0 10px}
            .da .da-title small {font-size:13px;font-weight:400;color:#566476;margin-left:8px}
            .da .da-bars {max-height:222px;overflow:auto;display:grid;gap:6px}
            .da .da-bar {display:grid;grid-template-columns:86px 1fr;align-items:center;gap:10px}
            .da .da-bar button,.da th button {color:#005da9;border:none;background:none;height:auto;text-align:right;padding:4px;font:inherit;overflow-wrap:anywhere}
            .da .da-bar button:focus-visible {outline-offset:-2px}
            .da .da-bar [aria-pressed=true],.da tr.da-picked {background:#e5f1ff;font-weight:650}
            .da .da-bar button:hover,.da th button:hover {text-decoration:underline}
            .da .da-track {display:flex;background:#f1f4f8;height:20px;border-radius:3px;overflow:hidden}
            .da .da-track span {background:var(--c)}
            .da .da-track span:hover {outline:2px solid #17202d;outline-offset:-2px}
            .da .da-scale {margin:6px 0 0 96px;display:flex;justify-content:space-between}
            .da .da-chart {position:relative}
            .da .da-chart svg {display:block;width:100%;height:220px;font:12px system-ui;overflow:visible}
            .da .da-tip {position:absolute;pointer-events:none;top:0;max-width:80%;background:white;padding:8px 12px;border:1px solid #b6c2d1;box-shadow:0 2px 8px #17202d20;border-radius:5px;line-height:1.7;font-size:13px;overflow-wrap:anywhere;z-index:2}
            .da .da-scroll {overflow:auto;max-height:400px}
            .da table {width:100%;border-collapse:separate;border-spacing:0;font-size:14px;white-space:nowrap}
            .da th,.da td {text-align:right;padding:8px 12px;border-bottom:1px solid #dce2ea}
            .da thead th {position:sticky;top:0;background:#f2f5f9;color:#40536c;font-weight:600;z-index:1}
            .da tr>th:first-child {position:sticky;left:0;background:#f2f5f9}
            .da tr.da-picked th {background:#d6eaff}
            .da thead tr>th:first-child {z-index:2}
            .da tbody tr {cursor:pointer}
            .da tbody tr:hover {background:#edf5ff}
            .da tfoot {font-weight:650;background:#f5f7fa;cursor:pointer}
            @container (max-width:820px) {
                .da .da-plots {grid-template-columns:minmax(0,1fr)}
                .da .da-kpi {grid-template-columns:repeat(2,minmax(0,1fr))}
            }
          </style>
          <div class="da">
            <div class="da-line da-controls">
              <div class="da-tabs" role="group" aria-label="表示量">
                <button data-unit="count" aria-pressed="true">個数</button>
                <button data-unit="mg" aria-pressed="false">質量 (mg)</button>
                <button data-unit="g" aria-pressed="false">質量 (g)</button>
                <button data-unit="count%" aria-pressed="false">個数比 (%)</button>
                <button data-unit="mass%" aria-pressed="false">質量比 (%)</button>
              </div>
              <button class="da-csv">全時刻・全粒径のCSVを保存</button>
            </div>
            <div class="da-kpi"></div>
            <div class="da-note"></div>
            <div class="da-warning"></div>
            <div class="da-legend da-line"></div>
            <div class="da-plots">
              <div>
                <div class="da-title da-bar-title"></div>
                <div class="da-bars"></div><div class="da-scale"></div>
              </div>
              <div>
                <div class="da-title da-series-title"></div>
                <div class="da-chart"><svg role="img" aria-label="浮遊・壁面付着・出口別累積流出の時間変化"></svg>
                  <div class="da-tip" hidden></div>
                </div>
              </div>
            </div>
            <div class="da-title da-table-title"></div>
            <div class="da-scroll" tabindex="0" aria-label="粒径別の収支表"><table></table></div>
          </div>`;
        const $ = selector => container.querySelector(selector);
        const graph = $(".da-chart svg"), tip = $(".da-tip");
        let summary, frame, group, onSelect, names, order, unit = "count", symbol;
        let series, barMax, toX, toY;
        const percent = () => unit.endsWith("%");
        const scale = g => unit.startsWith("count") ? g.weight : g.mass_kg * (unit === "mg" ? 1e6 : 1e3);
        const normalize = values => percent() ? values.map(n => values[0] ? 100 * n / values[0] : NaN) : values;
        const selected = () => group < 0 ? "全粒径" : summary.groups[group].diameter_um + " µm";
        const key = i => `<span class="da-key" style="--c:${color(i)}"></span>${names[i]}`;
        const total = (groups, index) => {
            const result = Array(names.length).fill(0);
            for (const g of groups) {
                const factor = scale(g);
                g.inventory[index].forEach((n, j) => { result[j] += n * factor; });
            }
            return normalize(result);
        };

        function prepare() {
            names = [...labels, ...summary.outlets.map(name => "出口 " + escape(name))];
            if (summary.version >= 2) names.push("入口から流出");
            order = [...names.slice(5).map((_, i) => i + 5), 1, 2, 3, 4];
            symbol = percent() ? "%" : unit === "count" ? "個" : unit;
            const groups = group < 0 ? summary.groups : [summary.groups[group]];
            series = summary.times.map((_, i) => total(groups, i));
            barMax = percent() ? 100 : Math.max(...summary.groups.map(g => g.count * scale(g)));
            $(".da-legend").innerHTML = order.map(j => `<span>${key(j)}</span>`).join("");
            $(".da-series-title").innerHTML = `時間変化 [${symbol}]<small>${escape(selected())}</small>`;
            drawTrend();
        }

        function drawTrend() {
            if (!series || !graph.clientWidth) return;
            const times = summary.times, last = times.length - 1;
            const w = graph.clientWidth, bottom = 182, top = 12;
            const high = percent() ? 100 : series[last][0] || 1;
            const tick = v => format(Number(v.toPrecision(4)));
            const yticks = Array.from({length: 5}, (_, i) => high * i / 4);
            const left = 12 + Math.max(...yticks.map(v => tick(v).length)) * 7.6;
            const right = w - Math.max(30, 4 * tick(times[last]).length);
            const span = times[last] - times[0] || 1;
            toX = i => left + (right - left) * (times[i] - times[0]) / span;
            toY = v => bottom - v * (bottom - top) / high;
            const svg = [];
            for (const v of yticks) {
                svg.push(`<path d="M${left},${toY(v)}H${right}" stroke="#dce2ea"/>
                    <text fill="#566476" x="${left-7}" y="${toY(v)+4}" text-anchor="end">${tick(v)}</text>`);
            }
            // A short final interval can otherwise place the last two labels on top of each other.
            const ticks = Math.min(last, Math.max(1, Math.floor((right-left)/84)));
            for (let j = 0; j <= ticks; j++) {
                const i = ticks ? Math.round(last*j/ticks) : 0;
                if (i && i !== last && right-toX(i) < 72) continue;
                svg.push(`<text fill="#566476" x="${toX(i)}" y="200" text-anchor="middle">${tick(times[i])}</text>`);
            }
            svg.push(`<text x="${(left+right)/2}" y="218" text-anchor="middle" fill="#566476">時刻 [s]</text>`);
            for (const j of order) {
                if (!series.some(row => row[j] > 0)) continue;
                let path = "", move = true;
                series.forEach((row, i) => {
                    if (!Number.isFinite(row[j])) { move = true; return; }
                    path += (move ? "M" : "L") + toX(i).toFixed(2) + "," + toY(row[j]).toFixed(2);
                    move = false;
                });
                const dash = ["none", "7 3", "2 3", "9 3 2 3"][order.indexOf(j) % 4];
                svg.push(`<path fill="none" d="${path}" stroke="${color(j)}" stroke-width="2.4" stroke-dasharray="${dash}">
                     <title>${names[j]}</title></path>`);
            }
            graph.innerHTML = svg.join("") + '<g class="da-marker"></g>';
            moveCursor(frame);
        }

        function moveCursor(index) {
            const marker = $(".da-marker");
            if (!marker) return;
            const x = toX(index);
            marker.innerHTML = `<path d="M${x},8V182" stroke="#40536c" stroke-dasharray="3 3"/>` +
                order.filter(j => series[index][j] > 0).map(j =>
                    `<circle cx="${x}" cy="${toY(series[index][j])}" r="3.7" stroke="white" fill="${color(j)}"/>`).join("");
        }
        graph.onpointermove = e => {
            if (!series || !toX) return;
            const x = e.clientX - graph.getBoundingClientRect().left;
            let lo = 0, hi = series.length - 1;
            while (lo < hi) {
                const mid = Math.floor((lo + hi) / 2);
                if (x > (toX(mid) + toX(mid+1)) / 2) lo = mid + 1;
                else hi = mid;
            }
            moveCursor(lo);
            tip.innerHTML = `<b>${format(summary.times[lo])} s</b><br>` +
                order.map(j => `${key(j)}　${format(series[lo][j])} ${symbol}`).join("<br>");
            tip.hidden = false;
            tip.style.left = x > graph.clientWidth / 2 ? "0" : "auto";
            tip.style.right = x > graph.clientWidth / 2 ? "auto" : "0";
        };
        graph.onpointerleave = () => { tip.hidden = true; if (series) moveCursor(frame); };

        function drawFrame() {
            tip.hidden = true;
            moveCursor(frame);
            const row = series[frame], groups = summary.groups;
            const time = format(summary.times[frame]) + " s";
            const exits = row.slice(5, 5+summary.outlets.length).reduce((sum, n) => sum+n, 0);
            const metrics = [[labels[0], row[0], 0], ["全出口の累積流出", exits, 5],
                             [labels[1], row[1], 1], [labels[2], row[2], 2]];
            $(".da-kpi").innerHTML = metrics.map(([label, value, index]) =>
                `<div style="--c:${color(index)}">${label} [${symbol}]<strong>${format(value)}</strong></div>`).join("");
            const tracked = groups.reduce((s, g, i) => s + (group < 0 || group === i ? g.inventory[frame][0] : 0), 0);
            $(".da-note").textContent = `${selected()}　${time}　投入済みの追跡粒子 ${format(tracked)} 個。` +
                (summary.track_all ? " 質量から粒径別の滴数を四捨五入し、1滴ずつ追跡しています。" :
                    summary.mode !== "count" ? " 個数は代表粒子の重みから換算した液滴数です。" : "") +
                (percent() ? " 各時刻の累積投入量に対する割合です。投入前は「—」で示します。" : "") +
                (summary.version >= 2 ? " 入口からの流出は全出口の累積流出に含めません。" :
                    " 旧形式の結果では入口からの流出は「その他境界」に含まれます。");
            $(".da-warning").textContent = row[4] > 0
                ? "追跡不能の粒子があります。出口通過、浮遊、付着のいずれにも含めていません。" : "";
            $(".da-bar-title").innerHTML = `粒径別の内訳 [${symbol}]<small>${time}</small>`;
            $(".da-table-title").innerHTML = `粒径別の収支 [${symbol}]<small>${time}　行を選択すると上の合計値と時間変化が切り替わります。</small>`;
            const button = (i, text) => `<button data-group="${i}" aria-pressed="${i===group}">${text}</button>`;
            const rows = groups.map(g => total([g], frame));
            const bars = $(".da-bars"), scrollTop = bars.scrollTop;
            bars.innerHTML = rows.map((values, i) => {
                const segments = order.filter(j => values[j] > 0).map(j =>
                    `<span style="--c:${color(j)};width:${100*values[j]/barMax}%" title="${names[j]}　${format(values[j])} ${symbol}"></span>`);
                return `<div class="da-bar">${button(i, escape(groups[i].diameter_um)+" µm")}
                     <div class="da-track">${segments.join("")}</div></div>`;
            }).join("");
            bars.scrollTop = scrollTop;
            $(".da-scale").innerHTML = [0, barMax/2, barMax].map(n => `<span>${format(n)}</span>`).join("");
            const columns = [0, ...order];
            const tableRow = (values, i) => `<tr data-group="${i}" class="${i===group?"da-picked":""}">
                <th scope="row">${button(i, i < 0 ? "全粒径" : escape(groups[i].diameter_um))}</th>
                ${columns.map(j => `<td title="${Number.isFinite(values[j]) ? values[j] : "—"}">${format(values[j])}</td>`).join("")}</tr>`;
            $("table").innerHTML = `<thead><tr><th scope="col">粒径 [µm]</th>
                ${columns.map(j => `<th scope="col">${j ? key(j) : labels[0]}</th>`).join("")}</tr></thead>
                <tbody>${rows.map(tableRow).join("")}</tbody><tfoot>${tableRow(total(groups,frame),-1)}</tfoot>`;
        }

        $(".da-csv").onclick = () => download(summary);
        $(".da-tabs").onclick = e => {
            if (!e.target.dataset.unit || !summary) return;
            unit = e.target.dataset.unit;
            for (const b of $(".da-tabs").children) b.setAttribute("aria-pressed", b.dataset.unit === unit);
            prepare();
            drawFrame();
        };
        $(".da").addEventListener("click", e => {
            const element = e.target.closest("[data-group]");
            if (!element) return;
            const panel = element.closest(".da-bars") || $("table");
            const index = Number(element.dataset.group);
            onSelect(index === group ? -1 : index);
            panel.querySelector(`button[data-group="${index}"]`)?.focus({preventScroll:true});
        });
        new ResizeObserver(drawTrend).observe(graph);
        return {
            update(next, frameIndex, groupIndex, onSelectGroup) {
                const changed = next !== summary || group !== groupIndex;
                summary = next;
                frame = frameIndex;
                group = groupIndex;
                onSelect = onSelectGroup;
                if (changed) prepare();
                drawFrame();
            },
            resize: drawTrend
        };
    };
})();
