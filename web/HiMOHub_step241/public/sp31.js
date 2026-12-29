'use strict';

(() => {
  const pal = Array.from({
    length: 512
  }, (_, i) => HimoPalette.cat(i));
  const roleNames = {
    'T': 'T cells',
    'B': 'B cells',
    'MonoMac': 'Monocytes / macrophages',
    'NK': 'NK cells',
    'DC': 'Dendritic cells'
  };
  const name = a => roleNames[a] || a,
    compact = x => x == null ? '—' : x === 0 ? '0' : Math.abs(x) < .001 ? x.toExponential(2) : fmt(+x.toPrecision(4)),
    n = x => +x.toFixed(2);
  const box = (width, height, s) => '<svg viewBox="0 0 ' + width + ' ' + height + '" fill="#112749" font-family="Arial" font-size="14" xmlns="http://www.w3.org/2000/svg">' + s + '</svg>';
  const point = (x, y, r, c) => '<circle cx="' + n(x) + '" cy="' + n(y) + '" r="' + n(r) + '" fill="' + c + '"/>';
  const fil = (x, top) => x <= 0 ? '#dce6ef' : shade30(x, top);
  function key(labs, colors) {
    return '<div class="key31">' + labs.map((v, i) => '<span><i style="background:' + colors[i % colors.length] + '"></i>' + e(v) + '</span>').join('') + '</div>';
  }
  const stats = a => [...a].map(compact);
  window.sp31 = async function (root, id, view, params) {
    root.className = 'sp31';
    const req = (view, d = {}) => get(ur('/api/sp31', {
        id,
        view,
        ...d
      })),
      link = (t, view, d = {}) => b30(ur('/api/sp31/download', {
        id,
        view,
        ...d
      }), t),
      jump = (view, extra = {}) => ur('/spatial', {
        id,
        view,
        ...(params.get('tissue') ? {
          tissue: params.get('tissue')
        } : {}),
        ...extra
      }),
      gene = s => a30(jump('expression', {
        gene: s
      }), s),
      $ = k => root.querySelector('[data-ui="' + k + '"]'),
      onerr = ex => err30(root, ex),
      heading = {
        linked: 'Linked maps',
        mix: 'Cell mixtures',
        role: 'Signaling roles',
        links: 'Spatial contacts',
        profile: 'Region markers'
      };
    root.textContent = 'Opening section…';
    try {
      const m = await req('info');
      root.innerHTML = '<div class="summary31"><b>' + e(heading[view]) + ' &nbsp; · &nbsp; ' + e(id) + ' &nbsp; · &nbsp; ' + fmt(m.n) + ' positions</b><div class="row30">' + link('Results ZIP', 'bundle') + (document.getElementById('st-zip') ? '' : link('Section PDF', 'pdf')) + '</div></div><div data-ui="controls"></div><div class="two31"><div data-ui="left"></div><div data-ui="right"></div></div><div data-ui="below"></div>';
      const L = $('left'),
        R = $('right'),
        B = $('below'),
        C = $('controls');
      let mapkey = 0,
        seq = 0;
      const geneTip = '<p class="small31">Contact strength sums ligand × receptor expression across adjacent positions. Signaling was not measured.</p>';
      const familyChoices = m.families.map((z, i) => [i, z.name + ' (' + fmt(z.pairs) + ')']);
      let state236 = {},
        outer236 = {};
      const sync236 = () => root.isConnected && history.replaceState(null, '', jump(view, {
        ...outer236,
        ...state236
      }));
      const urlState = extra => {
        outer236 = extra;
        sync236();
      };
      const match236 = params.get('id') === id && params.get('view') === view;
      let focus236 = match236 ? params.get('area') || '' : '';
      let level236 = match236 ? params.get('channel') : null;
      let size236 = match236 && Number.isInteger(+params.get('size')) && +params.get('size') >= 25 && +params.get('size') <= 190 ? +params.get('size') : 100;
      const touch236 = matchMedia('(pointer: coarse)').matches;
      let drag236 = !touch236;
      const choose = (field, max) => {
        let a = Number(params.get(field));
        return Number.isInteger(a) && a >= 0 && a < max ? a : 0;
      };
      async function chart(host, kind, args = {}, title = '', layer = 0) {
        const ticket = ++mapkey;
        host.innerHTML = '<p>Loading map…</p>';
        const isPie = kind === 'mix',
          dom = kind === 'domain',
          pair = kind === 'pair',
          regions = kind === 'family';
        let sub = level236 === null ? layer : Number(level236),
          region = focus236,
          drawId = 0;
        const run = async () => {
          const load = ++drawId;
          let r;
          const parts = region.split(',');
          if (region && (parts.length !== 4 || parts.some(k => !k.trim() || !Number.isFinite(Number(k))) || Number(parts[0]) >= Number(parts[2]) || Number(parts[1]) >= Number(parts[3]))) throw Error('Invalid area coordinates.');
          r = await req('map', {
            kind,
            ...args,
            ...(region ? {
              box: region,
              focus236: 1
            } : {})
          });
          if (ticket !== mapkey || load !== drawId) return;
          const labs = r.labels;
          const list = isPie ? [[-1, 'Mixture'], ...labs.map((v, i) => [i, name(v)])] : dom ? [] : [[0, 'Outgoing'], [1, 'Incoming'], ...(pair ? [[2, 'Expression status']] : [])];
          if (!list.some(([k]) => k === sub)) sub = layer;
          if (region && (!r.area || r.area.length !== 4 || r.area.some((v, i) => v !== +parts[i]))) throw Error('Reopen the area to verify its coordinates.');
          const X = r.xy.map(a => a[0]),
            Y = r.xy.map(a => a[1]);
          const xmin = Math.min(...X),
            xmax = Math.max(...X),
            ymin = Math.min(...Y),
            ymax = Math.max(...Y),
            sc = Math.min(566 / Math.max(.0001, xmax - xmin), 443 / Math.max(.0001, ymax - ymin)),
            cx = (xmin + xmax) / 2,
            cy = (ymin + ymax) / 2;
          const u = x => n(300 + sc * (x - cx)),
            v = y => n(237 + sc * (y - cy));
          if (touch236) drag236 = false;
          const rad = Math.min(isPie ? 19 : 14, Math.max(1.27, (isPie ? 172 : 185) / Math.sqrt(r.shown)));
          host.innerHTML = '<div class="bar30">' + (list.length ? sel('channel', 'Display', options(list)) : '') + '<label>Spot size<input type="range" aria-label="Spot size" min="25" max="190" value="100" style="width:100px"></label>' + (touch236 ? '<button data-area236 style="touch-action:manipulation" aria-pressed="' + drag236 + '">Select region</button>' : '') + '<button data-zoom>Reset</button>' + link('All positions', 'map', {
            kind,
            ...args
          }) + (region ? link('Region TSV', 'region236', {
            kind,
            ...args,
            box: region
          }) : '') + '</div><div class="focus31"><b>' + e(title) + '</b><button data-vector>SVG</button></div><div class="paper31 map31"></div><div class="keybox"></div><div class="hover31" aria-live="polite"></div><div class="small31">' + fmt(r.shown) + ' shown · ' + fmt(r.selected) + ' in view · ' + fmt(r.total) + ' in section.' + (region ? ' Counts in the map legend use all selected positions.' : touch236 ? '' : ' Drag across the map to enlarge a region.') + '</div>';
          const chart = host.querySelector('.map31'),
            tip = host.querySelector('.hover31'),
            range = host.querySelector('[type=range]'),
            pick = host.querySelector('[name=channel]');
          if (pick) {
            pick.value = String(sub);
            pick.onchange = () => {
              sub = Number(pick.value);
              draw();
            };
          }
          host.querySelector('[data-zoom]').onclick = () => {
            region = '';
            run().catch(onerr);
          };
          range.value = String(size236);
          range.onchange = () => {
            size236 = +range.value;
            draw();
          };
          const toggle = host.querySelector('[data-area236]');
          // A touch can land and lift on this button while the native click gets lost
          // after scrolling. Accept only a stationary single tap ending on the button.
          if (toggle) {
            let tap = null;
            toggle.addEventListener('touchstart', e => {
              const t = e.touches[0];
              tap = e.touches.length === 1 ? {
                x: t.clientX,
                y: t.clientY,
                id: t.identifier,
                time: e.timeStamp
              } : null;
            }, {
              passive: true
            });
            toggle.addEventListener('touchcancel', () => {
              tap = null;
            }, {
              passive: true
            });
            toggle.addEventListener('touchmove', e => {
              const t = e.touches[0];
              if (tap && (e.touches.length !== 1 || Math.hypot(t.clientX - tap.x, t.clientY - tap.y) > 9)) tap = null;
            }, {
              passive: true
            });
            toggle.addEventListener('touchend', e => {
              const t = e.changedTouches[0],
                start = tap;
              tap = null;
              if (!start || !e.cancelable || e.touches.length || !t || start.id !== t.identifier || e.timeStamp - start.time > 650 || Math.hypot(t.clientX - start.x, t.clientY - start.y) > 9 || document.elementFromPoint(t.clientX, t.clientY) !== toggle) return;
              e.preventDefault();
              toggle.click();
            }, {
              passive: false
            });
          }
          if (toggle) toggle.onclick = () => {
            drag236 = !drag236;
            toggle.setAttribute('aria-pressed', String(drag236));
            toggle.textContent = drag236 ? 'Drag on map' : 'Select region';
            toggle.style.background = drag236 ? '#164f80' : '';
            toggle.style.color = drag236 ? '#fff' : '';
            chart.querySelector('svg').style.touchAction = drag236 ? 'none' : 'pan-y pinch-zoom';
          };
          let legend = [];
          function draw() {
            if (ticket !== mapkey || !host.isConnected) return;
            focus236 = region;
            level236 = sub;
            state236 = {
              ...(region ? {
                area: r.area.join(',')
              } : {}),
              ...(sub === layer ? {} : {
                channel: sub
              }),
              ...(size236 === 100 ? {} : {
                size: size236
              })
            };
            sync236();
            const pie = isPie && sub === -1,
              status = pair && sub === 2;
            const size = rad * Number(range.value) / 100;
            legend = pie ? labs.map(name) : dom ? m.domains.map(x => 'Domain ' + x.domain) : status ? ['Neither', 'Ligand only', 'Receptor only', 'Both'] : [];
            const colors = status ? ['#dae4ee', '#E05F48', '#276D9F', '#726BAE'] : HimoPalette.forLabels(legend);
            let s = '',
              order = r.values.map((_, i) => i);
            if (!pie && !dom) order.sort((a, b) => r.values[a][sub] - r.values[b][sub]);
            const cap = r.scale[sub] || 1;
            for (const i of order) {
              let px = u(X[i]),
                py = v(Y[i]),
                a = r.values[i],
                z = a[sub];
              if (pie) {
                let start = -Math.PI * .5,
                  sm = a.reduce((a, b) => a + b, 0);
                if (sm === 0) {
                  s += point(px, py, size, '#dee6ee');
                  continue;
                }
                for (let j = 0; j < a.length; j++) {
                  let t = a[j] / sm;
                  if (t <= 0) continue;
                  if (t >= .9999) {
                    s += point(px, py, size, colors[j]);
                    break;
                  }
                  let b = start + 6.283185307179586 * t;
                  s += '<path fill="' + colors[j] + '" d="M' + px + ' ' + py + 'L' + n(px + size * Math.cos(start)) + ' ' + n(py + size * Math.sin(start)) + 'A' + n(size) + ' ' + n(size) + ' 0 ' + (t > .5 ? 1 : 0) + ' 1 ' + n(px + size * Math.cos(b)) + ' ' + n(py + size * Math.sin(b)) + 'Z"/>';
                  start = b;
                }
              } else s += point(px, py, size, dom ? colors[z - 1] : status ? colors[z] : fil(z, cap));
            }
            chart.innerHTML = box(600, 474, s);
            host.querySelector('.keybox').innerHTML = legend.length ? key(legend.map((l, j) => status ? l + ' (' + fmt(r.states[j]) + ')' : dom && r.frequencies ? l + ' (' + fmt(r.frequencies[j]) + ')' : l), colors) : '<div class="key31"><span>0</span><i class="ramp31"></i><span>≥ ' + compact(cap) + '</span><span>' + fmt(r.positive[sub]) + ' positive</span>' + (region ? '<span>Scale · full section</span>' : '') + '</div>';
            const sv = chart.querySelector('svg');
            const coords = ev => {
              let a = sv.getBoundingClientRect();
              return [(ev.clientX - a.left) * 600 / a.width, (ev.clientY - a.top) * 474 / a.height];
            };
            sv.style.touchAction = drag236 ? 'none' : 'pan-y pinch-zoom';
            let begin = null,
              pointer = null;
            const cancel = ev => {
              if (pointer === ev.pointerId) {
                pointer = null;
                begin = null;
                sv.querySelector('[data-selection]')?.remove();
              }
            };
            sv.onpointercancel = sv.onlostpointercapture = cancel;
            sv.onpointerdown = ev => {
              if (!drag236 || !ev.isPrimary || ev.button !== 0) return;
              pointer = ev.pointerId;
              begin = coords(ev);
              sv.setPointerCapture(ev.pointerId);
            };
            sv.onpointermove = ev => {
              let [x, y] = coords(ev),
                best = 625,
                j = -1;
              if (begin && pointer !== ev.pointerId) return;
              if (begin) {
                let a = sv.querySelector('[data-selection]');
                if (!a) {
                  sv.insertAdjacentHTML('beforeend', '<rect data-selection="" fill="#276D9F" fill-opacity=".12" stroke="#276D9F"/>');
                  a = sv.lastChild;
                }
                Object.entries({
                  x: Math.min(x, begin[0]),
                  y: Math.min(y, begin[1]),
                  width: Math.abs(x - begin[0]),
                  height: Math.abs(y - begin[1])
                }).forEach(([k, v]) => a.setAttribute(k, v));
                return;
              }
              for (let i = 0; i < X.length; i++) {
                let dst = (300 + sc * (X[i] - cx) - x) ** 2 + (237 + sc * (Y[i] - cy) - y) ** 2;
                if (dst < best) {
                  best = dst;
                  j = i;
                }
              }
              if (j < 0) {
                tip.textContent = '';
                return;
              }
              let a = r.values[j];
              tip.textContent = '(' + fmt(X[j]) + ', ' + fmt(Y[j]) + ')   ' + (pie ? a.map((v, i) => [i, v]).sort((a, b) => b[1] - a[1]).slice(0, 3).map(([i, v]) => name(labs[i]) + ' ' + compact(v)).join(' · ') : dom ? 'Domain ' + a[0] : status ? legend[a[2]] : labs[sub] + ' ' + compact(a[sub]));
            };
            sv.onpointerup = ev => {
              if (!begin || pointer !== ev.pointerId) return;
              let [x, y] = coords(ev),
                [a, b] = begin;
              begin = null;
              sv.querySelector('[data-selection]')?.remove();
              if (Math.abs(x - a) < 9 || Math.abs(y - b) < 9) return;
              region = [cx + (Math.min(x, a) - 300) / sc, cy + (Math.min(y, b) - 237) / sc, cx + (Math.max(x, a) - 300) / sc, cy + (Math.max(y, b) - 237) / sc].join(',');
              const last = drawId + 1;
              run().catch(ex => {
                if (drawId === last && ticket === mapkey) {
                  region = focus236;
                  tip.textContent = ex.message;
                }
              });
            };
            host.querySelector('[data-vector]').onclick = () => {
              const image = sv.cloneNode(true);
              image.querySelector('[data-selection]')?.remove();
              const info = document.createElementNS('http://www.w3.org/2000/svg', 'metadata');
              info.textContent = JSON.stringify({
                section: id,
                view,
                kind,
                ...args,
                title,
                channel: sub,
                size: size236,
                area: r.area || null,
                shown: r.shown,
                selected: r.selected,
                total: r.total,
                scale: r.scale,
                labels: labs,
                states: r.states,
                positive: r.positive,
                frequencies: r.frequencies,
                path: jump(view, {
                  ...outer236,
                  ...state236
                })
              });
              image.prepend(info);
              dl('Spatial_' + id + '_' + kind + '_' + (args.pair ?? args.family ?? '') + '_' + sub + (region ? '_region' : '') + '.svg', image.outerHTML, 'image/svg+xml');
            };
          }
          draw();
        };
        try {
          await run();
        } catch (ex) {
          if (ticket !== mapkey) return;
          if (!region) throw ex;
          host.innerHTML = '<p role="alert"></p><button>Open full section</button>';
          host.querySelector('p').textContent = ex.message;
          host.querySelector('button').onclick = () => {
            region = '';
            run().catch(onerr);
          };
        }
      }
      if (view === 'linked') {
        root.classList.add('linked31');
        const getv = k => C.querySelector('[name=' + k + ']');
        let spec = {
            a: 'c,0',
            b: '',
            gene: ''
          },
          mode = 'cluster',
          drag = 'a',
          imEnabled = true,
          showSize = 95;
        if (!params.get('id') || params.get('id') === id) for (const k of ['a', 'b', 'gene']) if (params.has(k)) spec[k] = params.get(k);
        if (spec.gene) mode = 'gene';
        C.innerHTML = '<p>Loading expression coordinates…</p>';
        const refresh = async (next = spec) => {
          let request = ++seq;
          const status = $('notice');
          if (status) status.textContent = 'Loading selection…';
          let x;
          try {
            x = await req('linked', next);
          } catch (ex) {
            if (request !== seq) return;
            if (status) {
              status.textContent = ex.message;
              return;
            }
            if (next.gene || next.a !== 'c,0' || next.b) {
              mode = 'cluster';
              await refresh({
                a: 'c,0',
                b: '',
                gene: ''
              });
              $('notice').textContent = ex.message + ' Showing default clusters.';
              return;
            }
            throw ex;
          }
          if (request !== seq) return;
          spec = {
            ...next,
            gene: x.gene
          };
          urlState(spec);
          const labels = x.clusters.map((_, j) => 'Cluster ' + (j + 1)),
            domains = m.domains.map(z => 'Domain ' + z.domain),
            labs = m.names.map(name);
          const pick = (key, label) => {
            const val = spec[key],
              custom = val && val.split(',').length === 5;
            return sel(key, label, options([...(key === 'b' ? [['', 'Rest of section']] : []), ...(custom ? [[val, val.startsWith('pc') ? 'PCA region' : 'Tissue region']] : []), ...labels.map((s, i) => ['c,' + i, s]), ...domains.map((s, i) => ['d,' + i, s]), ...labs.map((s, i) => ['l,' + i, s])]));
          };
          const fields = [['cluster', 'Expression clusters'], ['dom', 'Spatial domains'], ['lab', 'Reference lineage'], ['sel', 'A vs B'], ...(x.gene ? [['gene', x.gene]] : [])];
          C.innerHTML = '<div class="bar30">' + sel('display', 'Color', options(fields)) + '<form class="form31"><label>Gene<input name="marker" value="' + e(x.gene) + '" maxlength="80" placeholder="Gene symbol"></label><button type="submit">Plot</button></form>' + sel('draw', 'Draw region', options([['a', 'Group A'], ['b', 'Group B']])) + '<label>Point size<input name="size" type="range" min="20" max="200" value="' + showSize + '" style="width:95px"></label>' + (x.image ? '<label>Tissue image<input type="checkbox" name="photo" ' + (imEnabled ? 'checked' : '') + '></label>' : '') + link('All coordinates', 'linked', spec) + '</div><div data-ui="legend" class="key31"></div><div class="hover31" data-ui="notice"></div>';
          C.querySelector('form').onsubmit = ev => {
            ev.preventDefault();
            const gene = getv('marker').value.trim();
            mode = gene ? 'gene' : 'cluster';
            refresh({
              ...spec,
              gene
            }).catch(onerr);
          };
          getv('display').value = mode;
          getv('draw').value = drag;
          getv('draw').onchange = () => {
            drag = getv('draw').value;
          };
          const message = $('notice');
          const tip = 'Click to locate a spot in both maps. Drag to compare regions.';
          message.textContent = tip;
          const PC = i => fmt(+(x.variances[i] * 100).toFixed(2)) + '%';
          const points = x.points;
          const canvas = (root, title) => {
            root.innerHTML = '<div class="focus31"><b>' + e(title) + '</b><button>PNG</button></div><div class="canvas31"><canvas width="1280" height="912"></canvas></div>';
            const c = root.querySelector('canvas');
            root.querySelector('button').onclick = () => {
              const a = document.createElement('a');
              a.href = c.toDataURL();
              a.download = id + '_' + (root === L ? 'map' : 'pc') + '_' + mode + '.png';
              a.click();
            };
            return c;
          };
          const draw1 = canvas(L, 'Tissue coordinates'),
            draw2 = canvas(R, 'PC1 (' + PC(0) + ') × PC2 (' + PC(1) + ')');
          const image = x.image ? new Image() : null;
          let pin = -1,
            boxes = [],
            done = false,
            dragging = false;
          function mark() {
            if (pin < 0 || !done) return;
            const t = points[pin];
            for (const {
              c,
              xy,
              bg
            } of boxes) {
              const ctx = c.getContext('2d');
              ctx.drawImage(bg, 0, 0);
              const [u, v] = xy[pin];
              ctx.beginPath();
              ctx.arc(u, v, 14, 0, Math.PI * 2);
              ctx.strokeStyle = 'white';
              ctx.lineWidth = 8;
              ctx.stroke();
              ctx.strokeStyle = '#15163d';
              ctx.lineWidth = 4;
              ctx.stroke();
            }
            message.textContent = 'Position ' + t[0] + ' · ' + labels[t[5]] + ' · ' + domains[t[6]] + (t[7] >= 0 ? ' · ' + labs[t[7]] : '') + ' · ' + fmt(t[8]) + ' counts · ' + fmt(t[9]) + ' genes' + (x.gene ? ' · ' + x.gene + ' ' + compact(t[10]) : '');
          }
          function draw() {
            const palette = mode === 'sel' ? ['#d0deea', '#E05F48', '#276D9F', '#726BAE'] : mode === 'lab' ? HimoPalette.forLabels(labs) : pal;
            const keys = {
              cluster: labels.map((s, j) => s + ' (' + fmt(x.clusters[j]) + ')'),
              dom: domains,
              lab: labs,
              sel: ['Outside', 'A', 'B', 'Overlap']
            }[mode];
            $('legend').innerHTML = keys ? key(keys, palette) : '<span>' + e(x.gene) + ' · log1p CP10K</span><span>0</span><i class="ramp31"></i><span>≥ ' + compact(x.scale) + '</span>';
            const colors = points.map(t => mode === 'gene' ? fil(t[10], x.scale) : palette[t[{
              cluster: 5,
              dom: 6,
              lab: 7,
              sel: 11
            }[mode]]] || '#dae3ef');
            const order = points.map((_, j) => j);
            if (mode === 'gene' || mode === 'sel') {
              let j = mode === 'gene' ? 10 : 11;
              order.sort((a, b) => points[a][j] - points[b][j]);
            }
            boxes = [draw1, draw2].map((c, which) => {
              const img = !which && imEnabled && image?.naturalWidth;
              const xy = img ? x.pixels : points.map(t => which ? [t[3], t[4]] : [t[1], t[2]]);
              const X = xy.map(a => a[0]),
                Y = xy.map(a => a[1]);
              const x0 = img ? 0 : Math.min(...X),
                x1 = img ? image.naturalWidth : Math.max(...X),
                y0 = img ? 0 : Math.min(...Y),
                y1 = img ? image.naturalHeight : Math.max(...Y);
              const sc = Math.min(1235 / Math.max(.0001, x1 - x0), 865 / Math.max(.0001, y1 - y0)),
                sx = which ? -sc : sc,
                cx = (x0 + x1) / 2,
                cy = (y0 + y1) / 2;
              const coords = xy.map(([x, y]) => [640 + (x - cx) * sc, 456 + (y - cy) * sx]);
              const ctx = c.getContext('2d');
              ctx.fillStyle = '#fff';
              ctx.fillRect(0, 0, c.width, c.height);
              if (img) ctx.drawImage(image, 640 - cx * sc, 456 - cy * sc, x1 * sc, y1 * sc);
              const radius = showSize / 100 * Math.max(1.8, Math.min(15, (which ? 192 : 336) / Math.sqrt(points.length)));
              ctx.globalAlpha = img ? .68 : which ? .8 : 1;
              for (const i of order) {
                const [u, v] = coords[i];
                ctx.fillStyle = colors[i];
                ctx.beginPath();
                ctx.arc(u, v, radius, 0, 2 * Math.PI);
                ctx.fill();
              }
              ctx.globalAlpha = 1;
              if (which) {
                ctx.fillStyle = '#142750';
                ctx.font = 'bold 27px Arial';
                ctx.fillText('PC1', 65, 898);
                ctx.fillText('PC2', 7, 800);
                ctx.fillRect(27, 816, 3, 56);
                ctx.fillRect(27, 869, 65, 3);
              }
              const bg = document.createElement('canvas');
              bg.width = c.width;
              bg.height = c.height;
              bg.getContext('2d').drawImage(c, 0, 0);
              const pointAt = ev => {
                const a = c.getBoundingClientRect();
                return [(ev.clientX - a.left) * c.width / a.width, (ev.clientY - a.top) * c.height / a.height];
              };
              let origin = null;
              c.onpointerdown = ev => {
                origin = pointAt(ev);
                c.setPointerCapture(ev.pointerId);
                dragging = true;
              };
              c.onpointermove = ev => {
                if (!origin) return;
                const [a, b] = origin,
                  [u, v] = pointAt(ev);
                ctx.drawImage(bg, 0, 0);
                ctx.fillStyle = drag === 'a' ? '#ff704433' : '#276D9F33';
                ctx.fillRect(a, b, u - a, v - b);
                ctx.strokeStyle = drag === 'a' ? '#E05F48' : '#276D9F';
                ctx.lineWidth = 3;
                ctx.strokeRect(a, b, u - a, v - b);
              };
              c.onpointercancel = () => {
                origin = null;
                dragging = false;
                ctx.drawImage(bg, 0, 0);
                mark();
              };
              c.onpointerup = ev => {
                if (!origin) return;
                const [a, b] = origin,
                  [u, v] = pointAt(ev);
                origin = null;
                dragging = false;
                ctx.drawImage(bg, 0, 0);
                if (Math.abs(a - u) < 12 || Math.abs(b - v) < 12) {
                  let best = 2400;
                  coords.forEach(([m, n], i) => {
                    let dist = (m - u) ** 2 + (n - v) ** 2;
                    if (dist < best) {
                      best = dist;
                      pin = i;
                    }
                  });
                  mark();
                  return;
                }
                const A = [a, u].map(k => cx + (k - 640) / sc),
                  B = [b, v].map(k => cy + (k - 456) / sx);
                mode = 'sel';
                refresh({
                  ...spec,
                  [drag]: [which ? 'pc' : img ? 'img' : 'map', Math.min(...A), Math.min(...B), Math.max(...A), Math.max(...B)].join(',')
                }).catch(onerr);
              };
              return {
                c,
                xy: coords,
                bg
              };
            });
            done = true;
            mark();
          }
          if (image) {
            image.onload = () => {
              if (request === seq && !dragging) draw();
            };
            image.src = 'data:image/png;base64,' + x.image;
            getv('photo').onchange = () => {
              imEnabled = getv('photo').checked;
              draw();
            };
          }
          getv('display').onchange = () => {
            mode = getv('display').value;
            draw();
          };
          getv('size').onchange = () => {
            showSize = +getv('size').value;
            draw();
          };
          draw();
          const [u, v] = x.summary;
          B.innerHTML = '<p class="small31">' + fmt(points.length) + ' of ' + fmt(m.n) + ' positions displayed. Region summaries use every retained position. ' + (x.overlap ? fmt(x.overlap) + ' shared positions excluded from the comparison.' : '') + '</p><h3>Compare regions</h3><div class="bar30">' + pick('a', 'Group A') + pick('b', 'Group B') + '<button data-ui="showAB">Highlight A and B</button><button data-ui="clearAB">Reset</button><button data-ui="compare">Compare genes</button></div><div class="two31"><div data-ui="AB"></div><div data-ui="bars"></div></div><div data-ui="comparison"></div><details><summary>Expression analysis and downloads</summary><p>Each section has an independent PCA using ' + x.hv + ' genes with high variance in log1p counts per 10,000. K-means uses ' + x.variances.length + ' components, up to 30,000 positions for fitting and all positions for assignment. Expression clusters use RNA only. Spatial domains use neighborhood-smoothed reference weights. Neither label is shared across sections. Comparisons show descriptive mean differences between regions, without treating positions as independent patients.</p><div class="bar30">' + link('PCA model', 'components') + link('Cluster summaries', 'cluster') + '</div></details>';
          for (const k of ['a', 'b']) {
            const s = B.querySelector('[name=' + k + ']');
            s.value = spec[k];
            s.onchange = () => {
              mode = 'sel';
              refresh({
                ...spec,
                [k]: s.value
              }).catch(onerr);
            };
          }
          $('clearAB').onclick = () => {
            mode = 'cluster';
            refresh({
              a: 'c,0',
              b: '',
              gene: ''
            }).catch(onerr);
          };
          $('showAB').onclick = () => {
            getv('display').value = mode = 'sel';
            draw();
          };
          const rows = x.summary.map((t, i) => ({
            ...t,
            group: i ? 'B' : 'A'
          }));
          $('AB').innerHTML = table30({
            group: 'Group',
            n: 'Positions',
            counts: 'Median counts',
            features: 'Median features',
            ...(x.gene ? {
              mean: x.gene + ' mean',
              positive: '% positive'
            } : {})
          }, rows);
          let graph = tx30(8, 19, 'Top reference assignments') + rect30(412, 7, 14, 14, '#E05F48') + tx30(431, 19, 'A') + rect30(461, 7, 14, 14, '#276D9F') + tx30(480, 19, 'B');
          const reduce = t => t.n > 0 ? t.weights.map(j => j / t.n) : t.weights.map(() => 0);
          const one = reduce(u),
            two = reduce(v),
            pct = x => x > 0 && x < .001 ? '<0.1' : (x * 100).toFixed(1);
          let slot = 0;
          for (let j = 0; j < one.length; j++) {
            if (!one[j] && !two[j]) continue;
            const y = 33 + 26 * slot++;
            graph += tx30(3, y + 14, j ? labs[j - 1] : 'No positive weight') + rect30(186, y, 253 * one[j], 9, '#E05F48', '', window.plotFrame61.bar) + rect30(186, y + 10, 253 * two[j], 9, '#276D9F', '', window.plotFrame61.bar) + tx30(447, y + 14, pct(one[j]) + ' / ' + pct(two[j]) + '%');
          }
          if (slot) graph += window.plotFrame61.svg(186, 29, 253, 26 * slot);
          $('bars').innerHTML = '<div class="paper31">' + box(560, 45 + 26 * slot, graph) + '</div>';
          plotExport($('bars').firstChild, id + '_selected_lineages');
          $('compare').disabled = Math.min(u.n, v.n) < 5;
          const dest = $('comparison');
          if ($('compare').disabled) dest.textContent = 'Select at least five non-overlapping positions per group to compare genes.';
          $('compare').onclick = async () => {
            const args = {
              a: spec.a,
              b: spec.b
            };
            $('compare').disabled = true;
            dest.textContent = 'Comparing all measured genes…';
            try {
              const r = await req('contrast', args);
              if (request !== seq) return;
              const rows = r.genes.map((gene, j) => {
                const [one, two, pa, pb, delta] = r.stats[j];
                return {
                  gene,
                  one,
                  two,
                  pa,
                  pb,
                  delta
                };
              });
              dest.innerHTML = '<div class="focus31"><b>Expression by region · log1p CP10K</b>' + link('All measured genes', 'contrast', args) + '</div><div></div>';
              pages30(dest.lastChild, rows, {
                gene: 'Gene',
                one: 'A mean',
                two: 'B mean',
                pa: 'A positive (%)',
                pb: 'B positive (%)',
                delta: 'A − B'
              }, {
                gene: t => '<button data-sym="' + e(t.gene) + '">' + e(t.gene) + '</button>'
              }, id + '_comparison', 15);
              dest.onclick = ev => {
                const bt = ev.target.closest('[data-sym]');
                if (bt) {
                  mode = 'gene';
                  refresh({
                    ...spec,
                    gene: bt.dataset.sym
                  }).catch(onerr);
                  C.scrollIntoView({
                    block: 'start'
                  });
                }
              };
            } catch (ex) {
              dest.textContent = ex.message;
            } finally {
              if (request === seq) $('compare').disabled = false;
            }
          };
        };
        await refresh();
      } else if (view === 'mix') {
        await chart(L, 'mix', {}, 'Relative reference weights', -1);
        R.innerHTML = '<h3>Full section · contribution by domain</h3><div data-ui="heat"></div><p>Pie sectors show relative reference weights. Empty positions have no positive weight. Individual layers display the same coefficients.</p><div data-ui="mixlist"></div>';
        const vals = m.domains.flatMap(d => m.names.map((t, j) => ({
          row: name(t),
          col: 'Domain ' + d.domain,
          value: d.weights[j],
          measured: d.n
        })));
        matrix30($('heat'), vals, 'heat', 'value', id + '_domain_by_lineage');
        const rows = m.names.map((t, i) => ({
          lineage: name(t),
          n: m.counts[i],
          weight: m.domains.reduce((v, r) => v + r.weights[i] * r.n, 0) / m.n
        }));
        $('mixlist').innerHTML = table30({
          lineage: 'Reference',
          n: 'Top at positions',
          weight: 'Mean weight'
        }, rows);
        B.innerHTML = '<p>Reference profiles come from the HiMOHub named atlas. A weight describes transcriptomic similarity. The map does not estimate absolute cell fractions.</p>';
      } else if (view === 'profile') {
        C.innerHTML = '<div class="bar30">' + sel('domain', 'Select region', options(m.domains.map((r, i) => [i, 'Domain ' + r.domain + ' (' + fmt(r.n) + ')']))) + link('All domain markers', 'region') + '</div>';
        const select = C.querySelector('select');
        select.value = choose('domain', m.domains.length);
        async function change() {
          const domain = Number(select.value),
            cell = m.domains[domain],
            stamp = ++seq;
          urlState({
            domain
          });
          const a = await req('region', {
            domain
          });
          if (stamp !== seq) return;
          R.innerHTML = '<h3>Full section · domain ' + cell.domain + ' · ' + fmt(cell.n) + ' positions</h3><div class="small31">Median counts ' + fmt(cell.median_counts) + ' · Median genes ' + fmt(cell.median_genes) + '</div><div data-ui="genes"></div>';
          const rows = a.names.map((gene, j) => {
            const [mean, other, pct, outside, score] = a.values[j];
            return {
              gene,
              mean,
              other,
              pct,
              outside,
              score
            };
          }).sort((a, b) => b.score - a.score);
          pages30($('genes'), rows, {
            gene: 'Gene',
            mean: 'Mean',
            other: 'Rest',
            pct: '%+',
            outside: 'Rest %+',
            score: 'Score'
          }, {
            gene: x => gene(x.gene)
          }, id + '_region_' + cell.domain, 14);
        }
        B.innerHTML = '<p>Domain scores rank genes by the difference in mean log expression inside and outside the region, weighted by the square root of the larger detection fraction. Domains are defined separately in each section. Select a gene to view its full expression map.</p>';
        select.onchange = () => change().catch(onerr);
        await Promise.all([chart(L, 'domain', {}, 'Spatial domains'), change()]);
      } else if (view === 'links') {
        const a = await req('links');
        C.innerHTML = '<div class="bar30">' + sel('set', 'Interaction family', opts(m.families.slice(1).map(v => v.name), 'All pairs')) + sel('sig', 'Show', options([['all', 'All measured pairs'], ['contact', 'Positive contacts'], ['sig', 'BH q < 0.05']])) + link('All pairs', 'links') + link('Cell-type edges', 'sources') + '</div>';
        R.innerHTML = '<h3>' + fmt(m.pairs) + ' measured pairs · ' + fmt(m.contacts) + ' with contacts in section</h3><div data-ui="pairs"></div>';
        L.innerHTML = '<div data-ui="points"></div><div data-ui="context"></div>';
        const start = choose('pair', m.pairs);
        function change(x) {
          urlState({
            pair: x.i
          });
          const genes = [...new Set((x.ligand + '_' + x.receptor).split('_'))];
          $('context').innerHTML = '<div class="focus31">' + genes.map(gene).join('  ') + '</div><div>Section strength ' + compact(x.score) + ' · Expected ' + compact(x.expected) + ' · P ' + compact(x.p) + ' · q ' + compact(x.q) + '</div>';
          chart($('points'), 'pair', {
            pair: x.i
          }, x.ligand + ' → ' + x.receptor).catch(onerr);
        }
        const rows = $('pairs');
        function list(first = false) {
          const f = C.querySelector('[name=set]').value,
            s = C.querySelector('[name=sig]').value;
          const hits = a.rows.filter(t => (!f || t.family === f) && (s === 'all' || (s === 'sig' ? t.q != null && t.q < .05 : t.score > 0)));
          pages30(rows, hits, {
            ligand: 'Ligand',
            receptor: 'Receptor',
            family: 'Family',
            score: 'Strength',
            q: 'BH q'
          }, {
            ligand: t => '<button data-lr="' + t.i + '">' + e(t.ligand) + '</button>',
            q: t => compact(t.q),
            score: t => compact(t.score)
          }, id + '_spatial_LR', 13);
          if (first || hits.length) change(first ? a.rows[start] : hits[0]);else {
            $('points').innerHTML = '';
            $('context').innerHTML = '';
          }
        }
        rows.onclick = ev => {
          const b = ev.target.closest('[data-lr]');
          if (b) change(a.rows[+b.dataset.lr]);
        };
        C.onchange = () => list();
        list(true);
        B.innerHTML = geneTip + '<p class="small31">Expression status shows whether ligand and receptor transcripts are detected at the same position. Contact scores use adjacent positions and require all subunits. P values use a one-sided normal approximation to the within-field receptor permutation null. BH correction includes all measured pairs per section. Spatial autocorrelation can affect the screen.</p>';
        B.insertAdjacentHTML('beforeend', '<button data-ui="load">Show sender and receiver pairs</button><div data-ui="bubbleControls"></div><div data-ui="bubble"></div>');
        $('load').onclick = async () => {
          const ctl = $('bubbleControls'),
            target = $('bubble');
          $('load').disabled = true;
          try {
            target.textContent = 'Reading cell-type contacts…';
            const response = await fetch(ur('/api/sp31/download', {
              view: 'sources',
              id
            }));
            if (!response.ok) throw Error('Cell-type edges are unavailable.');
            const map = new Map(a.rows.map(t => [t.ligand + '|' + t.receptor, t]));
            const edges = (await response.text()).trim().split(/\r?\n/).slice(1).map(s => {
              const [l, r, u, v, w] = s.split('\t');
              return {
                pair: map.get(l + '|' + r),
                source: u,
                target: v,
                key: u + ' → ' + v,
                score: +w
              };
            }).filter(t => t.pair && t.score > 0);
            ctl.innerHTML = '<div class="bar30">' + sel('sender', 'Sender', opts(m.names.map(z => [z, name(z)]), 'All senders')) + sel('receiver', 'Receiver', opts(m.names.map(z => [z, name(z)]), 'All receivers')) + '<button data-save>Filtered edges</button></div>';
            $('load').hidden = true;
            let filtered = [];
            ctl.querySelector('[data-save]').onclick = () => saveRows(id + '_contacts', filtered.map(t => ({
              ligand: t.pair.ligand,
              receptor: t.pair.receptor,
              sender: t.source,
              receiver: t.target,
              strength: t.score,
              section_q: t.pair.q
            })));
            function redraw() {
              const u = ctl.querySelector('[name=sender]').value,
                v = ctl.querySelector('[name=receiver]').value;
              const f = C.querySelector('[name=set]').value,
                s = C.querySelector('[name=sig]').value;
              filtered = edges.filter(t => (!u || t.source === u) && (!v || t.target === v) && (!f || t.pair.family === f) && (s !== 'sig' || t.pair.q != null && t.pair.q < .05));
              ctl.querySelector('[data-save]').disabled = !filtered.length;
              if (!filtered.length) {
                target.textContent = 'No positive cell-type contacts meet these filters.';
                return;
              }
              const top = (arr, k, limit) => {
                const z = new Map();
                for (const t of arr) z.set(t[k], (z.get(t[k]) || 0) + t.score);
                return [...z.keys()].sort((i, j) => z.get(j) - z.get(i)).slice(0, limit);
              };
              const x = top(filtered, 'key', 14),
                selected = filtered.filter(t => x.includes(t.key)),
                y = top(selected, 'pair', 20),
                hits = selected.filter(t => y.includes(t.pair));
              const mx = Math.max(...hits.map(t => t.score)),
                h = 190 + 26 * y.length,
                w = 315 + x.length * 48;
              let z = '';
              y.forEach((r, i) => {
                const cy = 180 + 26 * i;
                z += line30(288, cy, w - 12, cy, '#dae3eb') + tx30(279, cy + 4, r.ligand + ' → ' + r.receptor, 'end', 'data-go="' + r.i + '" style="cursor:pointer" fill="#276D9F"');
              });
              x.forEach((label, j) => {
                const cx = 307 + j * 48;
                z += line30(cx, 162, cx, h - 21, '#dae3eb') + tx30(cx, 153, label, 'start', 'transform="rotate(-62 ' + cx + ' 153)"');
              });
              for (const t of hits) {
                const cx = 307 + 48 * x.indexOf(t.key),
                  cy = 180 + 26 * y.indexOf(t.pair);
                z += '<g data-go="' + t.pair.i + '"><title>' + e(t.key + ' · ' + t.pair.ligand + ' → ' + t.pair.receptor + ' · ' + compact(t.score)) + '</title>' + point(cx, cy, 1.25 + 10 * Math.sqrt(t.score / mx), fil(t.score, mx)) + '</g>';
              }
              target.innerHTML = '<p>Top ' + y.length + ' pairs in ' + x.length + ' sender–receiver combinations by summed strength. Size and color indicate contact strength up to ' + compact(mx) + '. Click a pair to view its map.</p>';
              const container = document.createElement('div');
              target.append(container);
              plot30(container, svg30(w, h, z + window.plotFrame61.svg(288, 162, w - 300, h - 183)), id + '_bubble');
              container.onclick = ev => {
                const t = ev.target.closest('[data-go]');
                if (t) {
                  change(a.rows[+t.dataset.go]);
                  L.scrollIntoView({
                    block: 'center'
                  });
                }
              };
            }
            ctl.onchange = redraw;
            C.addEventListener('change', redraw);
            redraw();
          } catch (ex) {
            target.textContent = ex.message;
            $('load').disabled = false;
          }
        };
      } else if (view === 'role') {
        C.innerHTML = '<div class="bar30">' + sel('family', 'Interaction family', options(familyChoices)) + sel('style', 'Network view', options([['scatter', 'Signaling roles'], ['edges', 'Spatial network'], ['strength', 'Strength matrix'], ['count', 'Contact count']])) + link('All families', 'role') + link('All cell-type pairs', 'sources') + '</div>';
        L.innerHTML = '<div data-ui="net"></div><div data-ui="legend"></div><div data-ui="scores"></div>';
        R.innerHTML = '<div data-ui="pathmap"></div><div data-ui="genes"></div>';
        B.innerHTML = '<h3>Signaling roles by family</h3><div class="bar30">' + sel('role', 'Activity', options([['outgoing', 'Outgoing'], ['incoming', 'Incoming']])) + sel('range', 'Families', options(Array.from({
          length: Math.ceil(m.families.length / 24)
        }, (_, j) => [j, 24 * j + 1 + ' – ' + Math.min((j + 1) * 24, m.families.length)]))) + '</div><div class="two31"><div data-ui="roleheat"></div><div><h3>Ligand–receptor pairs</h3><div data-ui="members"></div></div></div>' + geneTip + '<p class="small31">Family names use exact interaction matches in the local CellChat annotation index. All contacts also includes unclassified pairs. Each network assigns positions to their highest positive reference weight. Edges exclude positions without a match. The spatial layout uses median coordinates for each lineage.</p>';
        const select = C.querySelector('[name=family]'),
          style = C.querySelector('[name=style]'),
          role = B.querySelector('[name=role]'),
          range = B.querySelector('[name=range]');
        select.value = choose('family', m.families.length);
        let z;
        function roles() {
          let v = z[role.value],
            first = Number(range.value) * 24;
          const a = v.slice(first, first + 24).flatMap((row, j) => row.map((value, i) => ({
            row: m.families[first + j].name,
            col: name(m.names[i]),
            value,
            measured: z.counts[i]
          })));
          matrix30($('roleheat'), a, 'heat', 'value', id + '_role_' + role.value);
        }
        function network() {
          const pal = HimoPalette.forLabels(z.names.map(name));
          const A = z.strength,
            N = z.pairs,
            rows = z.names.map((s, j) => ({
              label: name(s),
              n: z.counts[j],
              outgoing: z.outgoing[z.index][j],
              incoming: z.incoming[z.index][j]
            }));
          $('scores').innerHTML = table30({
            label: 'Lineage',
            n: 'Positions',
            outgoing: 'Outgoing',
            incoming: 'Incoming'
          }, rows, {
            outgoing: t => compact(t.outgoing),
            incoming: t => compact(t.incoming)
          });
          const graph = $('net'),
            mode = style.value;
          $('legend').innerHTML = '';
          if (mode === 'count' || mode === 'strength') {
            const arr = mode === 'count' ? N : A;
            matrix30(graph, arr.flatMap((a, i) => a.map((value, j) => ({
              row: name(z.names[i]),
              col: name(z.names[j]),
              value,
              measured: rows[i].n
            }))), 'heat', 'value', id + '_contacts_' + mode);
            $('legend').textContent = 'Rows are senders. Columns are receivers.';
            return;
          }
          let s = '',
            dots = [];
          if (mode === 'scatter') {
            const xm = Math.max(...rows.map(t => t.outgoing), .000001),
              ym = Math.max(...rows.map(t => t.incoming), .000001);
            for (let i = 0; i < 5; i++) {
              let x = 83 + i * 110,
                y = 350 - i * 72;
              s += line30(83, y, 523, y, '#d4e1ef') + line30(x, 62, x, 350, '#d4e1ef') + tx30(76, y + 4, compact(ym * i / 4), 'end') + tx30(x, 375, compact(xm * i / 4), 'middle');
            }
            s += window.plotFrame61.svg(83, 62, 440, 288) + tx30(78, 27, 'Incoming strength') + tx30(302, 412, 'Outgoing strength', 'middle');
            dots = rows.map(t => [83 + 440 * t.outgoing / xm, 350 - 288 * t.incoming / ym]);
          } else {
            const a = z.centers.filter(Boolean);
            if (!a.length) {
              graph.textContent = 'No positive reference weights.';
              return;
            }
            const lim = [0, 1].map(j => [Math.min(...a.map(x => x[j])), Math.max(...a.map(x => x[j]))]);
            const xy = (p, j) => (p[j] - lim[j][0]) / Math.max(.00001, lim[j][1] - lim[j][0]) * (j ? 300 : 455) + (j ? 58 : 69);
            dots = z.centers.map(p => p ? [xy(p, 0), xy(p, 1)] : [0, 0]);
            const edges = A.flatMap((a, i) => a.map((value, j) => ({
              i,
              j,
              value
            }))).filter(t => t.value > 0).sort((a, b) => b.value - a.value);
            for (const t of edges.slice(0, 40).reverse()) {
              const {
                  i,
                  j,
                  value
                } = t,
                [x, y] = dots[i],
                [a, b] = dots[j],
                width = .8 + 5 * Math.sqrt(value / edges[0].value);
              const dx = a - x,
                dy = b - y,
                l = Math.hypot(dx, dy) || 1,
                ux = dx / l,
                uy = dy / l;
              const path = i === j ? 'M' + x + ' ' + y + 'c-60 -48 60 -48 0 0' : 'M' + x + ' ' + y + 'Q' + ((x + a) * .5 - uy * 15) + ' ' + ((y + b) * .5 + ux * 15) + ' ' + a + ' ' + b;
              s += '<path d="' + path + '" fill="none" stroke="' + pal[i] + '" opacity=".6" stroke-width="' + width + '"><title>' + e(rows[i].label + ' → ' + rows[j].label + ' · ' + compact(value)) + '</title></path>';
              if (i !== j && l > 30) {
                const xx = x + .68 * dx - uy * 6.5,
                  yy = y + .68 * dy + ux * 6.5;
                s += '<path transform="translate(' + xx + ' ' + yy + ') rotate(' + Math.atan2(dy, dx) * 180 / Math.PI + ')" d="M-6 -4 L6 0 L-6 4Z" fill="' + pal[i] + '"/>';
              }
            }
            s += tx30(20, 26, 'Strongest contacts at lineage centers');
          }
          const mx = Math.max(...z.counts, 1);
          rows.forEach((t, j) => {
            if (!t.n) return;
            const [x, y] = dots[j],
              r = 5 + 9 * Math.sqrt(t.n / mx);
            s += '<g><title>' + e(t.label + ' · ' + compact(t.outgoing) + ' out · ' + compact(t.incoming) + ' in') + '</title>' + point(x, y, r, pal[j]) + '</g>';
            if (mode === 'scatter' && (x > 134 || y < 310) || mode === 'edges') s += tx30(x, y - r - 4, z.names[j], 'middle', 'font-size="12"');
          });
          graph.innerHTML = '<div class="paper31">' + box(600, 430, s) + '</div>';
          plotExport(graph.firstChild, id + '_roles_' + mode);
          $('legend').innerHTML = key(z.names.map(name), pal);
        }
        async function change() {
          const family = Number(select.value),
            job = ++seq,
            hit = m.families[family];
          urlState({
            family
          });
          const next = await req('role', {
            family
          });
          if (job !== seq) return;
          z = next;
          network();
          roles();
          pages30($('members'), z.members, {
            ligand: 'Ligand',
            receptor: 'Receptor',
            score: 'Strength'
          }, {
            ligand: t => a30(jump('links', {
              pair: t.i
            }), t.ligand),
            score: t => compact(t.score)
          }, id + '_contacts_' + family, 12);
          $('genes').innerHTML = '<details><summary>' + z.genes.length + ' member genes</summary><div class="geneList31">' + z.genes.map(gene).join('') + '</div></details>';
          await chart($('pathmap'), 'family', {
            family
          }, hit.name);
        }
        select.onchange = () => change().catch(onerr);
        style.onchange = () => {
          if (z) network();
        };
        role.onchange = range.onchange = () => {
          if (z) roles();
        };
        await change();
      }
    } catch (ex) {
      onerr(ex);
    }
  };
})();
