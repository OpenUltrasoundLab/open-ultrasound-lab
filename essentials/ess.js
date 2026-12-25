/*! Open Ultrasound Lab Essentials, demo helpers. (c) 2026 M. Nguyen. Code: MIT license.
 *  Cite: M. Nguyen, Open Ultrasound Lab, https://openultrasoundlab.org, doi:10.5281/zenodo.23676982 */
(function(){
const $=(s,r)=>(r||document).querySelector(s),$$=(s,r)=>[...(r||document).querySelectorAll(s)],root=document.documentElement;
const E=window.E={$,$$};const redraws=[];
E.col=()=>{const s=getComputedStyle(root),g=n=>s.getPropertyValue('--'+n).trim();return{paper:g('paper'),panel:g('panel'),ink:g('ink'),muted:g('muted'),rule:g('rule'),grid:g('grid'),a:g('accent'),b:g('sig2'),c:g('sig3'),d:g('sig4'),wash:g('wash')}};
E.canvas=(cv,h)=>{const d=Math.min(devicePixelRatio||1,2.5),Z=cv.dataset.z?Math.max(cv.parentNode.clientWidth/354,.6):1,z=cv.dataset.z?(Z>1.2?Math.min(1.6,Z):Z):1,w=cv.dataset.z?354:Math.max(90,cv.clientWidth);if(cv.dataset.z){cv.style.width=354*z+'px';cv.style.margin='0 auto'}const W=Math.round(w*d*z),H=Math.round(h*d*z);if(cv.width!==W||cv.height!==H){cv.width=W;cv.height=H}cv.style.height=h*z+'px';const x=cv.getContext('2d');x.setTransform(d*z,0,0,d*z,0,0);x.__z=z;x.clearRect(0,0,w,h);return{x,w,h}};
E.text=(x,s,px,py,c,o)=>{o=o||{};x.save();x.font=(o.w||500)+' '+Math.max(o.s||13,11/(x.__z||1))+'px Archivo,"Helvetica Neue",Arial,sans-serif';x.textAlign=o.al||'left';x.textBaseline=o.bl||'middle';if(o.bg){const m=x.measureText(s).width,l=o.al==='center'?px-m/2:o.al==='right'?px-m:px;x.fillStyle=o.bg;x.fillRect(l-4,py-10,m+8,20)}x.fillStyle=c;x.fillText(s,px,py);x.restore()};
E.arrow=(x,a,b,c,d,col,w)=>{const t=Math.atan2(d-b,c-a);x.save();x.strokeStyle=x.fillStyle=col;x.lineWidth=w||2;x.beginPath();x.moveTo(a,b);x.lineTo(c-6*Math.cos(t),d-6*Math.sin(t));x.stroke();x.beginPath();x.moveTo(c,d);x.lineTo(c-10*Math.cos(t-.45),d-10*Math.sin(t-.45));x.lineTo(c-10*Math.cos(t+.45),d-10*Math.sin(t+.45));x.fill();x.restore()};
E.rng=s=>()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};
E.set=(id,v)=>{const e=document.getElementById(id);if(e&&e.textContent!==String(v))e.textContent=v};
E.val=id=>+document.getElementById(id).value;
/* demo: {id, draw(t), end(seconds, optional)}; play button sits on the picture; it pauses off screen */
E.demo=o=>{const b=$('#'+o.id),btn=$('.play',b);let on=false,t=o.t0||0,last=0,vis=true;
 const lab=()=>{if(btn)btn.textContent=on?'❚❚ Pause':'▶ Play'};
 const tick=n=>{if(!on)return;if(vis&&last)t+=Math.min(.06,(n-last)/1000);last=n;if(o.end&&t>=o.end()){t=o.end();on=false;lab()}if(vis)o.draw(t);if(on)requestAnimationFrame(tick)};
 const r=()=>o.draw(t);if(btn){const go=()=>{if(!on&&o.end&&t>=o.end())t=0;on=!on;last=0;lab();if(on)requestAnimationFrame(tick)};btn.onclick=go;const st=$('.stage',b);st.classList.add('go');st.onclick=go;lab()}
 $$('input',b).forEach(i=>i.addEventListener('input',()=>{if(o.input)o.input(i);r()}));
 if(window.IntersectionObserver)new IntersectionObserver(e=>{vis=e[0].isIntersecting}).observe(b);redraws.push(r);r();return{redraw:r,reset(){t=0;r()}}};
E.onDraw=f=>{redraws.push(f);f()};
const all=()=>redraws.forEach(f=>f());let rz;addEventListener('resize',()=>{clearTimeout(rz);rz=setTimeout(all,120)});if(document.fonts&&document.fonts.ready)document.fonts.ready.then(all);
/* theme */
const isDark=()=>{const t=root.getAttribute('data-theme');return t?t==='dark':matchMedia('(prefers-color-scheme:dark)').matches};
['#theme'].forEach(q=>{const tb=$(q);if(tb)tb.onclick=()=>{const v=isDark()?'light':'dark';root.setAttribute('data-theme',v);try{localStorage.setItem('oul-theme',v)}catch(e){}all()}});
matchMedia('(prefers-color-scheme:dark)').addEventListener('change',all);
/* same setting after Back and in other open tabs */
const sync=()=>{let v=null;try{v=localStorage.getItem('oul-theme')}catch(e){}if(v!==root.getAttribute('data-theme')){v?root.setAttribute('data-theme',v):root.removeAttribute('data-theme');all()}};
addEventListener('pageshow',e=>{if(e.persisted)sync()});addEventListener('storage',e=>{if(e.key==='oul-theme')sync()});
/* menu, one-line location, back and next */
const loc=$('#loc'),sec=$('#secs'),mb=$('#menu'),hs=$$('main h2[id]');
if(loc&&sec){const pn=$('.pn',sec),mid=()=>{const c=$('ol [aria-current]',pn)||$('.mi [aria-current]',pn);if(c){const r=c.getBoundingClientRect(),p=pn.getBoundingClientRect();if(r.top<p.top+60||r.bottom>p.bottom-20)pn.scrollTop+=r.top-p.top-p.height/3}};
 const show=v=>{sec.hidden=!v;loc.setAttribute('aria-expanded',v);mb.setAttribute('aria-expanded',v);if(v)mid()};loc.onclick=mb.onclick=()=>show(sec.hidden);
 sec.addEventListener('click',e=>{if(e.target.closest('a'))show(false)});document.addEventListener('click',e=>{if(e.target.isConnected&&!sec.contains(e.target)&&!loc.contains(e.target)&&!mb.contains(e.target))show(false)});document.addEventListener('keydown',e=>{if(e.key==='Escape')show(false)});
 const s=$('#locs'),home=s?s.textContent:'';let q=0,was=null;const spy=()=>{q=0;let h=null;for(const x of hs)if(x.getBoundingClientRect().top<130)h=x;if(scrollY>9&&innerHeight+scrollY>root.scrollHeight-4)h=hs[hs.length-1]||h;if(h===was)return;was=h;if(s){s.textContent=h?h.dataset.short||h.textContent.trim():home;const b=$('b',loc);if(b)b.hidden=/^\d+\.\d/.test(s.textContent)}
  $$('ol a[aria-current]',pn).forEach(a=>a.removeAttribute('aria-current'));const l=h&&$$('ol a',pn).find(a=>a.getAttribute('href')==='#'+h.id);if(l)l.setAttribute('aria-current','true');mid()};addEventListener('scroll',()=>{if(!q)q=requestAnimationFrame(spy)},{passive:true});spy();mid()}
/* ‹ › walk through the sections, then on to the neighboring module */
const pv=$('#prev'),nx=$('#next');if(pv&&nx){const top=h=>h.getBoundingClientRect().top,to=h=>h.scrollIntoView({block:'start',behavior:'instant'});
 nx.addEventListener('click',e=>{const h=hs.find(h=>top(h)>80);if(h&&innerHeight+scrollY<root.scrollHeight-4){e.preventDefault();to(h)}});
 pv.addEventListener('click',e=>{const h=[...hs].reverse().find(h=>top(h)<60);if(scrollY>8){e.preventDefault();h?to(h):scrollTo({top:0,behavior:'instant'})}})}
/* one list of everything: open a module's sections, or search all of them */
const N=window.NAV||[],base=document.body.dataset.d||'',item=(m,x,full)=>{const l=document.createElement('li'),a=document.createElement('a'),b=document.createElement('b');l.className='k'+x[0];a.href=base+m[0]+'/index.html'+(x[1]?'#'+x[1]:'');b.textContent=x[0]==='d'?'Demo '+x[2]:x[0]==='i'?'Intermediate':x[2];a.append(b,' '+x[3]);if(((window.DEEPS||{})[m[0]]||[]).includes(x[1])){const z=document.createElement('span');z.className='dt';z.textContent='Intermediate';a.append(' ',z)}if(full){const s=document.createElement('small');s.textContent=(m[1]?m[1]+'. ':'')+m[2];a.append(s)}l.append(a);return l};
$$('.xp').forEach(b=>b.onclick=()=>{const r=b.parentElement;let o=r.nextElementSibling;if(!o||o.tagName!=='OL'){o=document.createElement('ol');o.hidden=true;const m=N.find(m=>m[0]===b.dataset.m);m[3].filter(x=>x[0]==='s').forEach(x=>o.append(item(m,x)));r.after(o)}o.hidden=!o.hidden;b.setAttribute('aria-expanded',!o.hidden)});
const nq=$('#nq');if(nq){const nr=$('#nr'),tr=$('.tree'),norm=s=>s.normalize('NFD').replace(/[̀-ͯ]/g,'').toLowerCase().replace(/λ/g,'lambda').replace(/[–−]/g,'-');let run=null,L=[],wait=0;
 const get=()=>{if(wait)return;wait=1;const s=document.createElement('script');s.src=base+'find.js';s.onload=()=>{const X={};window.FIND.forEach(f=>X[f[0]+'#'+f[1]]=f[2]);N.forEach(m=>{L.push({m,x:['m','',m[1],m[2]],t:norm(m[2]),k:1.35});m[3].forEach(x=>L.push({m,x,t:norm(x[3]),k:x[0]==='s'?1.15:1.05}))});L.forEach(o=>o.x_=X[o.m[0]+'#'+o.x[1]]||'');const docs=L.map(o=>({t:o.t,x:norm(o.x_+' '+o.m[2]),k:o.k}));run=window.oulEngine(docs,norm);go()};document.head.append(s)};
 const go=()=>{const v=nq.value.trim();nr.innerHTML='';nr.hidden=!v;tr.hidden=!!v;if(!v)return;const p=document.createElement('li');p.className='cnt';if(!run){p.textContent='Loading…';nr.append(p);get();return}const hit=run(v),M=hit.slice(0,25);p.textContent=!hit.length?'Nothing found. Try another word.':(hit.full?'':'No part has all these words. Closest first. ')+(hit.length>25?'Best 25 of '+hit.length:hit.length+' found');nr.append(p);M.forEach(h=>{const o=L[h.i];nr.append(item(o.m,o.x,o.x[0]!=='m'))})};
 nq.addEventListener('focus',get);nq.oninput=go;nq.addEventListener('keydown',e=>{if(e.key==='Enter'){const a=$('a',nr);if(a&&!nr.hidden)location.href=a.href}else if(e.key==='Escape'&&nq.value){nq.value='';go();e.stopPropagation()}})}
/* key-term cards */
const G=window.GLOSS||{},Y={};$$('script.syms').forEach(s=>Object.assign(Y,JSON.parse(s.textContent)));
const pop=document.createElement('div');pop.id='pop';pop.hidden=true;pop.setAttribute('role','status');document.body.appendChild(pop);let cur=null,pin=false,tm=0;
const el=(t,c,x)=>{const e=document.createElement(t);if(c)e.className=c;if(x)e.textContent=x;return e};
const close=()=>{clearTimeout(tm);pop.hidden=true;if(cur){cur.classList.remove('up');if(cur.matches('.t'))cur.setAttribute('aria-expanded','false')}cur=null;pin=false};
const show=b=>{close();const s=b.getAttribute('data-s'),g=s?Y[s]:G[b.getAttribute('data-t')];if(!g)return;cur=b;b.classList.add('up');pop.innerHTML='';
 if(s){const h=el('b'),m=document.createElementNS('http://www.w3.org/1998/Math/MathML','math');m.append(b.cloneNode(true));h.append(m);const p=el('p');p.append(h,'  '+g[1]);pop.append(p);if(g[2])pop.append(el('div','kv2',g[2]==='no unit'?'No unit':'Unit: '+g[2]));if(g[3])pop.append(el('div','kv2','Typical: '+g[3]))}
 else{b.setAttribute('aria-expanded','true');pop.append(el('b','',g.n),el('div','say','Say: '+g.say),el('p','',g.d));if(g.o){const p=el('p','oul');p.append(el('span','','In the full lab: '),g.o+' ');const l=el('a','','Module '+g.m);l.href=g.u;p.append(l);pop.append(p)}}
 pop.hidden=false;const rs=b.getClientRects(),r=rs[rs.length-1],w=pop.offsetWidth;pop.style.left=Math.max(12,Math.min(root.clientWidth-w-12,r.left+scrollX))+'px';const bx=b.closest('.m'),bt=bx?bx.getBoundingClientRect():null,lo=bt?bt.bottom:r.bottom,hi=bt?bt.top:rs[0].top;let y=lo+scrollY+6;if(lo+pop.offsetHeight+10>innerHeight&&hi-pop.offsetHeight-8>50)y=hi+scrollY-pop.offsetHeight-6;pop.style.top=y+'px'};
const hit=e=>e.target.closest&&e.target.closest('.t,[data-s]');
document.addEventListener('click',e=>{const b=pop.contains(e.target)?null:hit(e);if(!b){if(!pop.contains(e.target))close();return}if(b===cur&&pin){close();return}if(b!==cur)show(b);pin=true});
/* mouse: open after a short rest, stay while the pointer is on the word or the card; a click keeps it open */
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;clearTimeout(tm);if(pop.contains(e.target))return;const b=hit(e);if(b===cur&&cur)return;if(b){if(!pin)tm=setTimeout(()=>show(b),250)}else if(cur&&!pin)tm=setTimeout(close,cur.closest('.m')?600:300)});
document.addEventListener('keydown',e=>{if(e.key==='Escape')close()});
/* reading level: opens or closes the second layer everywhere, remembers it, and keeps your place */
const D=$$('details.deep');if($$('[data-depth]').length){let lv=0;try{lv=+localStorage.getItem('ess-depth')||0}catch(e){}
 const mark=()=>{$$('[data-depth]').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.depth===lv));const b=$('#depth');if(b)b.setAttribute('aria-pressed',!!lv)};
 const setLv=(v,keep)=>{lv=v;root.style.overflowAnchor='none';let a=null,y=0;if(keep){a=$$('main>h2,main>p,main>.demo,main>figure').find(e=>e.getBoundingClientRect().bottom>60);y=a?a.getBoundingClientRect().top:0}D.forEach(d=>d.open=!!lv);mark();all();if(a)scrollBy({top:a.getBoundingClientRect().top-y,behavior:'instant'});setTimeout(()=>root.style.overflowAnchor='',300);try{localStorage.setItem('ess-depth',lv)}catch(e){}};
 $$('[data-depth]').forEach(b=>b.onclick=()=>setLv(+b.dataset.depth,1));const b=$('#depth');if(b)b.onclick=()=>setLv(lv?0:1,1);D.forEach(d=>d.addEventListener('toggle',()=>{if(d.open)all()}));setLv(lv)}
/* derivations: one step at a time; the drawing builds up with the steps */
$$('.stp').forEach(o=>{const L=[...o.children],f=o.parentNode.querySelector('.dfig');if(L.length<2)return;let i=0;o.classList.add('on');const n=document.createElement('div');n.className='stn';const a=document.createElement('button'),s=document.createElement('span'),b=document.createElement('button');a.className=b.className='btn';a.type=b.type='button';a.textContent='‹ Back';b.textContent='Next ›';s.setAttribute('role','status');n.append(a,s,b);o.after(n);
 const go=k=>{i=Math.max(0,Math.min(L.length-1,k));L.forEach((l,q)=>l.classList.toggle('now',q===i));s.textContent='Step '+(i+1)+' of '+L.length;a.disabled=!i;b.disabled=i===L.length-1;if(f)$$('[data-k]',f).forEach(g=>g.classList.toggle('off',+g.dataset.k>i+1))};a.onclick=()=>go(i-1);b.onclick=()=>go(i+1);go(0)});
$$('.copy').forEach(b=>b.onclick=()=>{const t=b.nextElementSibling.textContent;(navigator.clipboard?navigator.clipboard.writeText(t):Promise.reject()).then(()=>{b.textContent='Copied'},()=>{const r=document.createRange();r.selectNodeContents(b.nextElementSibling);const s=getSelection();s.removeAllRanges();s.addRange(r);b.textContent='Selected: copy it now'})});
/* links to one place: share or copy; an incoming link opens what is folded, sets the sliders and marks the spot */
const toast=document.createElement('div');toast.id='toast';toast.setAttribute('role','status');document.body.appendChild(toast);let tt=0;const say=t=>{toast.textContent=t;toast.classList.add('on');clearTimeout(tt);tt=setTimeout(()=>toast.classList.remove('on'),2200)};
const demoOf=i=>{const e=document.getElementById(i);return e&&e.matches('.anc')?e.nextElementSibling:null};
$$('.lk').forEach(l=>l.addEventListener('click',e=>{e.preventDefault();e.stopPropagation();const i=l.getAttribute('href').slice(1),d=demoOf(i);let h=i;if(d)$$('input',d).forEach(x=>{if(x.id&&x.value!==x.defaultValue)h+='~'+x.id.replace(/^.*-/,'')+'='+x.value});
 const u=location.href.split('#')[0]+'#'+h,m=h!==i?'Link copied, with your settings':'Link copied';
 if(navigator.share&&matchMedia('(pointer:coarse)').matches){navigator.share({title:document.title,url:u}).catch(()=>{});return}
 (navigator.clipboard?navigator.clipboard.writeText(u):Promise.reject()).then(()=>say(m),()=>{try{history.replaceState(null,'','#'+h)}catch(e){}say('Copy the address from the address bar')})}));
const land=()=>{const p=decodeURIComponent(location.hash.slice(1)).split('~'),e=p[0]&&document.getElementById(p[0]);if(!e)return;for(let x=e;x;x=x.parentElement)if(x.tagName==='DETAILS')x.open=true;
 const d=demoOf(p[0]);if(d)p.slice(1).forEach(q=>{const [k,v]=q.split('='),x=$$('input',d).find(i=>i.id&&i.id.replace(/^.*-/,'')===k);if(x&&isFinite(v)){x.value=v;x.dispatchEvent(new Event('input',{bubbles:true}))}});
 all();requestAnimationFrame(()=>{e.scrollIntoView({block:'start'});const m=d||e;m.classList.add('mark');setTimeout(()=>m.classList.remove('mark'),2600)})};
addEventListener('hashchange',land);if(location.hash.length>1)setTimeout(land,60);
/* home: the last page read */
try{const c=$('#cont');if(c){const v=JSON.parse(localStorage.getItem('ess-last')||'null');if(v){c.textContent='Continue: '+v.t;c.href=v.p+'/index.html'}}else if($('.seg [data-depth]')){localStorage.setItem('ess-last',JSON.stringify({p:location.pathname.replace(/\/(index\.html)?$/,'').split('/').pop(),t:$('h1').textContent}))}}catch(e){}
/* map: search and filter */
const mq=$('#mq');if(mq){const M=$$('.mm'),B=$$('[data-f]'),mo=$('#mo');let f='a';const wide=innerWidth>900;
 const go=()=>{const v=mq.value.trim().toLowerCase(),on=v||f!=='a';let n=0;M.forEach(m=>{const own=v&&m.querySelector('summary').textContent.toLowerCase().includes(v);let k=0;$$('li',m).forEach(l=>{const ok=(f==='a'||l.dataset.k===f)&&(!v||own||(l.textContent+' '+(l.dataset.w||'')).toLowerCase().includes(v));l.hidden=!ok;k+=ok});n+=k;m.hidden=on&&!k;m.open=v?k>0:(f!=='a'||wide)});$$('main h2[id^=part-]').forEach(h=>{let e=h.nextElementSibling,s=0;while(e&&e.matches('.mm')){s+=!e.hidden;e=e.nextElementSibling}h.hidden=!s});$('#mn').textContent=on?n+' found':'';mo.textContent=M.some(m=>!m.hidden&&!m.open)?'Open all':'Close all'};
 mq.oninput=go;B.forEach(b=>b.onclick=()=>{f=b.dataset.f;B.forEach(x=>x.classList.toggle('on',x===b));go()});mo.onclick=()=>{const o=M.some(m=>!m.hidden&&!m.open);M.forEach(m=>m.open=o);mo.textContent=o?'Close all':'Open all'};go()}
/* self-check */
$$('.qz').forEach(q=>{const bs=$$('button',q),w=$('.why',q);bs.forEach(b=>b.onclick=()=>{bs.forEach(x=>{x.classList.remove('ok','no')});const ok=b.hasAttribute('data-ok');b.classList.add(ok?'ok':'no');w.hidden=false;$('b',w).textContent=ok?'Right. ':'Not quite. '})});
/* swipe left/right for next/previous, never from a demo or a slider */
let sx=0,sy=0,sk=true;addEventListener('touchstart',e=>{sk=e.touches.length>1||!!e.target.closest('.demo,input,button,.secs');sx=e.touches[0].clientX;sy=e.touches[0].clientY},{passive:true});
addEventListener('touchend',e=>{if(sk||String(getSelection()))return;const dx=e.changedTouches[0].clientX-sx,dy=e.changedTouches[0].clientY-sy;if(Math.abs(dx)>110&&Math.abs(dy)<40){const a=$(dx<0?'#next':'#prev');if(a&&a.href&&a.getAttribute('aria-disabled')!=='true')location.href=a.href}},{passive:true});
/* glossary filter */
const fi=$('main>input.find:not(#mq):not(#nq)');if(fi)fi.oninput=()=>{const v=fi.value.trim().toLowerCase();$$('ol.words li').forEach(l=>l.hidden=v&&!l.textContent.toLowerCase().includes(v))};
})();
/* compact demo helper: D(id, height, draw(p, values, time), {end, t0}) */
(function(){const E=window.E;E.TAU=Math.PI*2;
E.cmap=q=>{const m=Math.min(1,Math.abs(q)),b=.12+.88*m;return q>=0?[255*Math.min(1,b*1.15),255*Math.max(0,m-.35)*1.35,20*m]:[20*m,255*Math.max(0,m-.25)*1.2,255*Math.min(1,b*1.15)]};
/* Speckle: many random scatterers (complex Gaussian numbers) times their strength amp(i,j), blurred by beam width (sx) and pulse length (sz, both in pixels), then the envelope. sx may depend on the row. add(i,j): smooth coherent echoes such as points and walls. Mean energy is 1 where amp is 1. */
E.field=(W,H,sx,sz,seed,amp,wrap)=>{const r=E.rng(seed),fx=typeof sx==='function'?sx:()=>sx,ker=s=>{s=Math.max(.3,s);const n=Math.max(1,Math.ceil(2.6*s)),k=[];let q=0;for(let i=-n;i<=n;i++){const e=Math.exp(-i*i/(2*s*s));k.push(e);q+=e*e}return[n,k.map(e=>e/Math.sqrt(q))]};let mx=0;for(let j=0;j<H;j++)mx=Math.max(mx,fx(j));const px=wrap?0:Math.ceil(2.6*mx)+1,pz=Math.ceil(2.6*sz)+1,w=W+2*px,h=H+2*pz,out=[],[nz,kz]=ker(sz);
 for(let c=0;c<2;c++){const a=new Float32Array(w*h),b=new Float32Array(W*h),o=new Float32Array(W*H);for(let j=0;j<h;j++)for(let i=0;i<w;i++){const g=Math.sqrt(-Math.log(r()+1e-12))*Math.cos(6.283185*r());a[j*w+i]=amp?g*amp(i-px,j-pz):g}
  for(let j=0;j<h;j++){const [n,k]=ker(fx(Math.max(0,Math.min(H-1,j-pz))));for(let i=0;i<W;i++){let s=0;for(let q=-n;q<=n;q++){let I=i+px+q;if(wrap)I=(I+w)%w;if(I>=0&&I<w)s+=k[q+n]*a[j*w+I]}b[j*W+i]=s}}
  for(let j=0;j<H;j++)for(let i=0;i<W;i++){let s=0;for(let q=-nz;q<=nz;q++){const J=j+pz+q;if(J>=0&&J<h)s+=kz[q+nz]*b[J*W+i]}o[j*W+i]=s}out.push(o)}return out};
E.speck=(W,H,sx,sz,seed,amp,add,wrap)=>{const [a,b]=E.field(W,H,sx,sz,seed,amp,wrap),o=new Float32Array(W*H);for(let j=0;j<H;j++)for(let i=0;i<W;i++){const q=j*W+i;o[q]=Math.hypot(a[q]+(add?add(i,j):0),b[q])}return o};
/* amplitude to gray: off is the level (dB) of average tissue below white, dr the shown range */
E.gray=(a,off,dr)=>Math.max(0,Math.min(255,255*(1+(20*Math.log10(a+1e-7)-off)/dr)));
/* the same in a fan: angle x range, widening with range, read out at a point */
E.fan=(NA,NR,sa,sr,seed,amp,wrap)=>{const e=E.speck(NA,NR,sa,sr,seed,amp,null,wrap);return(a,r)=>{let i=Math.floor(a),j=Math.floor(r);const u=a-i,v=r-j;if(j<0||j>=NR-1)return 0;let k=i+1;if(wrap){i=(i%NA+NA)%NA;k=(k%NA+NA)%NA}else if(i<0||k>=NA)return 0;return(e[j*NA+i]*(1-u)+e[j*NA+k]*u)*(1-v)+(e[(j+1)*NA+i]*(1-u)+e[(j+1)*NA+k]*u)*v}};
E.D=(id,ht,draw,o)=>{const box=document.getElementById(id),cv=box.querySelector('canvas'),ins=[...box.querySelectorAll('input')],off=document.createElement('canvas');
 const d=E.demo(Object.assign({id,draw(t){const c=E.col(),q=E.canvas(cv,typeof ht==='function'?ht():ht),v={};ins.forEach(i=>{const k=i.id.slice(id.length+1);v[k]=+i.value;const u=document.getElementById(i.id+'-o');if(u&&u.dataset.u!=='-')u.textContent=(+i.value).toLocaleString('en-US').replace(/^-/,'−')+u.dataset.u});
  box.querySelectorAll('.chipset button').forEach(b=>b.classList.toggle('on',document.getElementById(b.dataset.for).value===b.dataset.v));const x=q.x,p={x,w:q.w,h:q.h,c,
  T:(s,a,b,col,op)=>E.text(x,s,a,b,col||c.ink,op),A:(a,b,e,f,col,w)=>E.arrow(x,a,b,e,f,col||c.ink,w),out:r=>{for(const k in r)E.set(id+(document.getElementById(id+'-q-'+k)?'-q-':'-')+k,typeof r[k]==='string'?r[k].replace(/(^|[\s(])-(?=\d)/g,'$1−'):r[k])},set:(k,s)=>E.set(id+'-'+k+'-o',s),
  L:(a,b,e,f,col,w,ds)=>{x.save();x.strokeStyle=col;x.lineWidth=w||2;if(ds)x.setLineDash(ds);x.beginPath();x.moveTo(a,b);x.lineTo(e,f);x.stroke();x.restore()},
  R:(a,b,w,h,col,al,r)=>{x.save();x.globalAlpha=al==null?1:al;x.fillStyle=col;x.beginPath();x.roundRect(a,b,Math.max(0,w),Math.max(0,h),r||0);x.fill();x.restore()},
  C:(a,b,r,col,al,st)=>{x.save();x.globalAlpha=al==null?1:al;x.beginPath();x.arc(a,b,Math.max(0,r),0,6.2832);if(st){x.strokeStyle=col;x.lineWidth=st;x.stroke()}else{x.fillStyle=col;x.fill()}x.restore()},
  probe:(a,b,w,s)=>{p.R(a-(w||60)/2,b,w||60,26,c.ink,1,6);if((w||60)>=40)p.T(s||'probe',a,b+13,c.paper,{al:'center',w:600})},
  img:(W,H,f,a,b,w,h,sm)=>{off.width=W;off.height=H;const g=off.getContext('2d'),m=g.createImageData(W,H);for(let j=0;j<H;j++)for(let i=0;i<W;i++){const k=f(i,j),n=4*(j*W+i);if(k.length){m.data[n]=k[0];m.data[n+1]=k[1];m.data[n+2]=k[2]}else m.data[n]=m.data[n+1]=m.data[n+2]=k;m.data[n+3]=255}g.putImageData(m,0,0);x.imageSmoothingEnabled=sm!==false;x.drawImage(off,a,b,w,h)},
  ax:(X0,X1,Y0,Y1,o)=>{o=o||{};const l=o.l||44,r=q.w-(o.r||14),tp=o.t||28,b=q.h-(o.b||38),X=u=>l+(r-l)*(u-X0)/(X1-X0),Y=u=>b-(b-tp)*(u-Y0)/(Y1-Y0),cl=f=>{x.save();x.beginPath();x.rect(l,tp-1,r-l,b-tp+2);x.clip();f();x.restore()};
   for(let u=Y0;u<=Y1+1e-9;u+=o.ys||1){p.L(l,Y(u),r,Y(u),c.grid,1);p.T((o.yf||(z=>+z.toFixed(2)))(u),l-6,Y(u),c.muted,{al:'right'})}for(let u=X0;u<=X1+1e-9;u+=o.xs||1)p.T((o.xf||(z=>+z.toFixed(2)))(u),X(u),b+13,c.muted,{al:u>=X1-1e-9?'right':'center'});
   if(o.yl)p.T(o.yl,4,11);if(o.xl)p.T(o.xl,(l+r)/2,q.h-9,c.ink,{al:'center'});
   return{X,Y,l,r,t:tp,b,line:(f,col,w,ds)=>cl(()=>{x.strokeStyle=col;x.lineWidth=w||3;if(ds)x.setLineDash(ds);x.beginPath();for(let i=0;i<=240;i++){const u=X0+(X1-X0)*i/240,y=Y(f(u));i?x.lineTo(X(u),y):x.moveTo(X(u),y)}x.stroke()}),
    fill:(f,col,al)=>cl(()=>{x.globalAlpha=al||.18;x.fillStyle=col;x.beginPath();x.moveTo(l,b);for(let i=0;i<=240;i++){const u=X0+(X1-X0)*i/240;x.lineTo(X(u),Y(f(u)))}x.lineTo(r,b);x.fill()}),dot:(u,y,col)=>p.C(X(u),Math.max(tp,Math.min(b,Y(y))),6,col||c.ink),
    hl:(y,s,col,lf)=>{p.L(l,Y(y),r,Y(y),col,2,[6,4]);if(s)p.T(s,lf?l+4:r-2,Y(y)-11,col,{al:lf?'left':'right',w:600,bg:c.paper})},vl:(u,s,col)=>{p.L(X(u),tp,X(u),b,col,1.5,[4,4]);if(s)p.T(s,X(u)+5,tp+10,col,{w:600,bg:c.paper})}}}};draw(p,v,t)}},o||{}));
 box.querySelectorAll('.chipset button').forEach(b=>b.addEventListener('click',()=>{const i=document.getElementById(b.dataset.for);i.value=b.dataset.v;i.dispatchEvent(new Event('input',{bubbles:true}))}));return d};
/* guided settings: one tap sets the sliders and says what to look for */
document.querySelectorAll('.demo .tap').forEach(q=>{const b=q.closest('.demo'),n=q.querySelector('.note'),B=[...q.querySelectorAll('button[data-go]')];let own=false;const cur=B.find(z=>{const S=JSON.parse(z.dataset.go);return Object.keys(S).every(k=>+(document.getElementById(b.id+'-'+k)||document.getElementById(k)).value===S[k])});if(cur)cur.setAttribute('aria-pressed','true');B.forEach(z=>z.onclick=()=>{own=true;const S=JSON.parse(z.dataset.go);for(const k in S){const i=document.getElementById(b.id+'-'+k)||document.getElementById(k);i.value=S[k]}b.querySelectorAll('input')[0].dispatchEvent(new Event('input',{bubbles:true}));own=false;B.forEach(y=>y.setAttribute('aria-pressed',y===z));n.textContent=z.dataset.n;n.hidden=false});b.addEventListener('input',()=>{if(!own){B.forEach(y=>y.setAttribute('aria-pressed','false'));n.hidden=true}})});
/* knobs */
document.querySelectorAll('.knob').forEach(b=>{const K=JSON.parse(b.dataset.k),kn=b.querySelector('.knobs'),ke=b.querySelector('.eff'),W={g:'better',b:'worse',n:'mixed'};const show=i=>{[...kn.children].forEach((z,j)=>z.setAttribute('aria-pressed',i===j));ke.innerHTML=K[i][1].map(r=>`<li class="${r[2]}"><i aria-hidden="true">${r[0]==='+'?'▲':'▼'}</i><span><b>${r[1]}</b> goes ${r[0]==='+'?'up':'down'}<em>${W[r[2]]}</em></span><span>${r[3]}</span></li>`).join('')};K.forEach((k,i)=>{const z=document.createElement('button');z.type='button';z.textContent=k[0];z.onclick=()=>show(i);kn.appendChild(z)});show(0)});
})();
/* spoken names and values for sliders: the readout with its unit, grouped under the demo title */
document.querySelectorAll('.demo').forEach(d=>{const h=d.querySelector('header'),c=d.querySelector('.ctl');if(h&&c){const k=h.cloneNode(true);k.querySelectorAll('.real,.lk,.dt').forEach(e=>e.remove());c.setAttribute('role','group');c.setAttribute('aria-label',k.textContent.replace(/\s+/g,' ').trim())}});
document.querySelectorAll('label>input[type=range]').forEach(i=>{const o=i.parentNode.querySelector('output');if(!o)return;const f=()=>{const s=o.textContent.trim();if(s)i.setAttribute('aria-valuetext',s)};f();new MutationObserver(f).observe(o,{childList:true,characterData:true,subtree:true})});

/* reset: back to the starting values; enabled once something differs */
document.querySelectorAll('.demo .rst').forEach(r=>{const b=r.closest('.demo'),I=[...b.querySelectorAll('input[type=range],input[type=hidden]')],V=I.map(i=>i.value),B=[...b.querySelectorAll('.tap button[data-go]')];
 const same=()=>I.every((i,k)=>i.value===V[k]),upd=()=>{r.disabled=same()};b.addEventListener('input',()=>setTimeout(upd,0));b.addEventListener('click',e=>{if(e.target.closest('.chipset,.tap'))setTimeout(upd,0)});upd();
 r.onclick=()=>{I.forEach((i,k)=>{i.value=V[k]});if(I[0])I[0].dispatchEvent(new Event('input',{bubbles:true}));const n=b.querySelector('.tap .note');if(n)n.hidden=true;B.forEach(z=>{const S=JSON.parse(z.dataset.go);z.setAttribute('aria-pressed',Object.keys(S).every(k=>+(document.getElementById(b.id+'-'+k)||document.getElementById(k)).value===S[k]))});upd()}});
