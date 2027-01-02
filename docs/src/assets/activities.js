// Numerical illustrations. The history and renewal data are compiled by Julia.
(() => {
  "use strict"
  const figures = window.PathogenFigures
  const one = (node, query) => node.querySelector(query)
  const all = (node, query) => Array.from(node.querySelectorAll(query))
  const el = (node, id) => one(node, "[data-part='" + id + "']")
  const wrap = (key, cls="") => `<div data-part="${key}" class="${cls}"></div>`
  const val = (node,key) => el(node,key).value
  const frac = (x,n=1) => (x * 100).toFixed(n) + "%"
  const show = (n,places=2) => n == null ? "—" : n.toFixed(places).replace("-","−")
  const missing = "—"
  const set = (root,key,value) => { el(root,key).innerHTML = value }
  const title = (top,headline) => `<div class="pg-upper">${top}</div><div class="pg-head">${headline}</div>`
  const stats = rows => rows.map(([label,value,note="",colour="blue"]) => `
    <div class="pg-stat" style="border-color:var(--${colour})">
      <span>${label}</span><strong>${value}</strong><small>${note}</small>
    </div>`).join("")
  const table = (caption,fields,rows,focus=-1) => `
    <div class="pg-table" tabindex="0" role="region" aria-label="${caption}"><table>
    <caption>${caption}</caption><thead><tr>${fields.map(h=>`<th scope="col">${h}</th>`).join("")}</tr></thead>
    <tbody>${rows.map((row,i)=>`<tr class="${i===focus?"pg-now":""}"><th scope="row">${row[0]}</th>${row.slice(1).map(v=>`<td>${v}</td>`).join("")}</tr>`).join("")}</tbody>
    </table></div>`
  const details = (key,text) => `<details><summary>${text}</summary>${wrap(key)}</details>`
  const legend = items => `<div class="pg-key">${items.map(([glyph,colour,label]) =>
    `<span><b style="color:var(--${colour})" aria-hidden="true">${glyph}</b> ${label}</span>`).join("")}</div>`
  const select = (label,key,options) => `<label>${label}<select data-part="${key}">${
    options.map(([v,name,active])=>`<option value="${v}" ${active ? "selected":""}>${name}</option>`).join("")
  }</select></label>`
  const button = (key,label,cls="") => `<button type="button" class="${cls}" data-part="${key}">${label}</button>`
  const slider = (label,key,lo,hi,start) => `<label class="pg-control">${label}
    <span class="pg-value" data-part="${key}Value"></span>
    <input type="range" min="${lo}" max="${hi}" value="${start}" data-part="${key}">
  </label>`
  const range = (a,b,d=1) => Array.from({length:Math.max(0,Math.floor((b-a)/d)+1)},(_,i)=>a+i*d)
  const svg = (w,h,label,content) => `
    <svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${label}" viewBox="0 0 ${w} ${h}">
      <title>${label}</title>${content}
    </svg>`
  const text = (x,y,value,anchor="start",cls="") =>
    `<text x="${x}" y="${y}" text-anchor="${anchor}" class="${cls}">${value}</text>`
  const line = (x1,y1,x2,y2,colour="rule",width=1,attr="") =>
    `<line x1="${x1}" x2="${x2}" y1="${y1}" y2="${y2}" stroke="var(--${colour})" stroke-width="${width}" ${attr}/>`
  const rect = (x,y,w,h,colour,attr="") =>
    `<rect x="${x}" y="${y}" width="${Math.max(0,w)}" height="${Math.max(0,h)}" fill="var(--${colour})" ${attr}/>`
  const dot = (x,y,r=4,colour="blue",attr="") =>
    `<circle cx="${x}" cy="${y}" r="${r}" fill="var(--${colour})" ${attr}/>`
  const curve = (points,colour="blue",width=2.5,attr="") =>
    `<polyline points="${points.map(p=>p.join(",")).join(" ")}" fill="none" stroke="var(--${colour})" stroke-linejoin="round" stroke-width="${width}" ${attr}/>`
  const wChart = root => Math.max(264, Math.floor(el(root,"plot").clientWidth || 630))
  function watch(root,draw) {
    let previous = root.clientWidth
    if (typeof ResizeObserver === "undefined") return window.addEventListener("resize",draw)
    new ResizeObserver(entries => {
      const w = entries[0].target.clientWidth
      if (w && previous!==w) {previous=w; draw()}
    }).observe(root)
  }
  // Animation always starts on request. Pause on navigation or loss of focus.
  function player(root,advance,delay) {
    const play = el(root,"play")
    let timer
    function pause(){
      clearInterval(timer)
      timer = undefined
      play.textContent = "Play"
      play.setAttribute("aria-pressed","false")
    }
    pause()
    play.onclick = () => {
      if(timer) return pause()
      play.textContent = "Pause"
      play.setAttribute("aria-pressed","true")
      if (!advance()) return pause()
      timer = setInterval(() => { if(!advance()) pause() },delay)
    }
    root.addEventListener("input",pause)
    document.addEventListener("visibilitychange",()=>{if(document.hidden) pause()})
    root.addEventListener("pg-pause",pause)
    return pause
  }
  const steps = () => `<div class="pg-actions">
    ${button("back","Back")}${button("next","Next step","pg-primary")}
    ${button("play","Play")}${button("reset","Start over")}
  </div>${wrap("progress","pg-legend")}
  <div data-part="stage" class="pg-stage" aria-live="polite" aria-atomic="true"></div>`
  function walk(root,count,draw,delay=2950){
    let position=0
    const refresh = () => {
      el(root,"back").disabled = !position
      el(root,"next").textContent = position===count-1 ? "Replay" : "Next step"
      set(root,"progress",range(0,count-1).map(k=>`<span class="pg-dot ${k<=position?"now":""}"></span>`).join(""))
      draw(position)
    }
    const advance = () => {
      position = (position+1)%count
      refresh()
      return position < count-1
    }
    const pause = player(root,advance,delay)
    const reset = () => {pause(); position=0; refresh()}
    el(root,"reset").onclick = reset
    el(root,"back").onclick = () => {pause(); position=Math.max(0,position-1); refresh()}
    el(root,"next").onclick = () => {pause(); advance()}
    watch(root,refresh)
    refresh()
    reset.refresh=refresh
    return reset
  }
  const stage = (root,step,count,heading,explanation) =>
    set(root,"stage",`<div class="pg-position">${step+1} of ${count} · ${heading}</div>${explanation}`)
  function scrub(root,min,max,value,title){
    return `<div class="pg-scrubber">
      ${button("play","Play","pg-primary")}
      <input type="range" min="${min}" max="${max}" value="${value}" aria-label="${title}" data-part="cursor">
      <span class="pg-value" data-part="readout"></span>
    </div>`
  }
  function animateCursor(root,draw,delay){
    const node=el(root,"cursor")
    root.addEventListener("input",draw)
    watch(root,draw)
    player(root,()=>{
      node.value = +node.value >= +node.max ? +node.min : +node.value+1
      draw()
      return +node.value < +node.max
    },delay)
    draw()
  }

  function status(root){
    root.innerHTML = title("One person · SIS", "What does a final test tell us about earlier infection?") +
      `<div class="pg-form">${select("Last visit","test",[["neg","Negative"],["pos","Positive"],["none","Missed, ignorable"]])}
      ${slider("Sensitivity","sens",0,100,80)}${slider("Specificity","spec",0,100,90)}</div>` +
      wrap("plot","pg-figure") + legend([["●","blue","Never infected"],["■","teal","Infected earlier, susceptible now"],["▲","rust","Infectious now"]]) +
      scrub(root,0,100,100,"Time within follow-up") + wrap("status","pg-stats") +
      `<div class="pg-stage" data-part="explain" aria-live="polite"></div>
      <div class="pg-actions">${button("original","Reset to the negative test")}</div>` +
      details("table","Check the three probabilities")
    const T=Math.log(4)
    const draw=()=>{
      const mode=val(root,"test"), sens=+val(root,"sens")/100, spec=+val(root,"spec")/100
      for (const key of ["sens","spec"]){
        set(root,key+"Value",val(root,key)+"%")
        el(root,key).disabled=mode==="none"
      }
      const positive = mode==="pos"
      const I = mode==="none"?1:(positive?sens:1-sens)
      const S = mode==="none"?1:(positive?1-spec:spec)
      const evidence = (3*I+5*S)/8
      const pos=+val(root,"cursor")
      set(root,"readout",pos+"% of T")
      el(root,"cursor").setAttribute("aria-valuetext",pos+" percent of follow-up")
      if (!evidence) {
        for (const area of ["plot","table","status"]) set(root,area,"")
        set(root,"explain","This observation has probability zero at the selected sensitivity and specificity. A conditional probability is undefined.")
        return
      }
      function mass(t) {
        const never=Math.exp(-t/2), infectious=-Math.expm1(-t)/2
        const recovered=(1-never)*(1-never)/2
        // Future visits weight the two susceptible groups in the same way.
        const change=-Math.expm1(t-T)/2
        const fromS = change*I+(1-change)*S
        const fromI = change*S+(1-change)*I
        return [never*fromS/evidence, recovered*fromS/evidence, infectious*fromI/evidence]
      }
      const series=range(0,100).map(k=>mass(T*k/100))
      const v=series[pos]
      const W=wChart(root), H=246, lo=46, right=W-16
      const X=i=>lo+(right-lo)*i/100, Y=p=>202-183*p
      let ink=""
      for(const a of [0,.25,.5,.75,1]) ink+=line(lo,Y(a),right,Y(a))+text(lo-7,Y(a)+4,frac(a,0),"end","note")
      for(const a of [0,25,50,75,100]) ink+=text(X(a),225,a===100?"T":a===0?"0":a+"%","middle","note")
      const colours=["blue","teal","rust"]
      for(const col of [0,1,2]){
        const pts=series.map((p,i)=>[X(i),Y(p[col])])
        ink+=curve(pts,colours[col],2.8,["",'stroke-dasharray="7 4"','stroke-dasharray="3 3"'][col])
      }
      const x=X(pos)
      ink+=line(x,11,x,208,"ink",1.25)
      const a=Y(v[0]), b=Y(v[1]), c=Y(v[2])
      ink+=dot(x,a,5,"blue") + rect(x-5,b-5,10,10,"teal") +
        `<polygon points="${x},${c-6} ${x-6},${c+5} ${x+6},${c+5}" fill="var(--rust)"/>`
      set(root,"plot",svg(W,H,"Probabilities through follow-up, conditional on the final visit",ink))
      set(root,"status",stats([
        ["Ever by this time",frac(v[1]+v[2]),"Includes recovery"],
        ["Recovered",frac(v[1]),"Susceptible again","teal"],
        ["Infectious",frac(v[2]),"Currently in I","rust"]
      ]))
      const final=series[100]
      const message=mode==="none" ? "Missing this visit was assumed independent of disease." :
        `The probability of this result before testing is ${frac(evidence,2)}.`
      const info=mode==="none"?"":I===S?" The test gives no information at these settings.":
        sens+spec<1?" This test gives a positive more often when susceptible than when infectious.":""
      set(root,"explain",message+info+` At the final visit, <strong>${frac(final[1]+final[2])}</strong> have had an episode and <strong>${frac(final[2])}</strong> are infectious, among people with the same evidence.`)
      set(root,"table",table("Condition on the final result at every time",
        ["Time","Never","Recovered","Infectious"],[...new Set([0,25,50,75,pos,100])].sort((a,b)=>a-b)
          .map(i=>[i+"% of T",...series[i].map(p=>frac(p,2))])))
    }
    el(root,"original").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      for(const [key,v] of Object.entries({test:"neg",sens:80,spec:90,cursor:100})) el(root,key).value=v
      draw()
    }
    animateCursor(root,draw,55)
  }
  function exposure(root){
    root.innerHTML=title("Four people · SIR","Who contributes to the likelihood?") +
      wrap("plot","pg-figure") + legend([["┅","axis","Susceptible"],["━","blue","Infectious"],["···","teal","Removed"]])+
      wrap("totals","pg-stats")+steps()+details("table","See every interval")
    const edges=[0,1,2,3,4,6]
    const histories=[[0,3],[1,4],[2,6],[Infinity,Infinity]]
    const intervals=edges.slice(0,-1).map((l,k)=>{
      const days=edges[k+1]-l
      const S=histories.filter(([a])=>a>l).length
      const I=histories.filter(([a,b])=>a<=l && l<b).length
      return [l+"–"+edges[k+1],days,S,I,S*days,I*days,S*I*days]
    })
    const messages=[
      "Person 1 is already infectious. Three people could acquire infection.",
      "Person 2 joins the infectious group. Each of two susceptible people is exposed to two possible sources.",
      "Only person 4 remains susceptible. Each of the three infectious people contributes to that person's risk.",
      "Person 1 has left the infectious group. The two remaining sources still expose person 4.",
      "Two days pass with one possible source and one susceptible person. Person 4 stays susceptible throughout."
    ]
    walk(root,5,k=>{
      const W=wChart(root), X=t=>32+(W-53)*t/6, y=i=>38+39*i
      let ink=rect(X(edges[k]),12,X(edges[k+1])-X(edges[k]),164,"wash",'rx="4"')
      for(const day of range(0,6)) ink+=line(X(day),14,X(day),185)+text(X(day),201,day,"middle","note")
      histories.forEach(([start,end],i)=>{
        const a=Math.min(6,start), b=Math.min(6,end)
        ink+=text(8,y(i)+4,i+1,"start","label")
        if(a>0) ink+=line(X(0),y(i),X(a),y(i),"axis",2.2,'stroke-dasharray="5 4"')
        if(a<6) ink+=line(X(a),y(i),X(b),y(i),"blue",7)+dot(X(a),y(i),5,"blue")
        if(b<6) ink+=line(X(b),y(i),X(6),y(i),"teal",3,'stroke-dasharray="2 4"')
        if(end<=6) ink+=rect(X(end)-4,y(i)-4,8,8,"teal")
      })
      const t=(edges[k]+edges[k+1])/2, x=X(t)
      const susceptible=[], infectious=[]
      histories.forEach(([a,b],i)=>{if(t<a) susceptible.push(i); else if(t<b) infectious.push(i)})
      infectious.forEach((source,j)=>susceptible.forEach((recipient,i)=>{
        const dx=(j*susceptible.length+i-(infectious.length*susceptible.length-1)/2)*Math.min(11,(W-53)/32)
        ink+=line(x+dx,y(source)+6,x+dx,y(recipient)-7,"rust",1.8,'class="pg-draw"')+
         dot(x+dx,y(recipient)-6,3,"rust")
      }))
      const row=intervals[k]
      set(root,"plot",svg(W,213,"Infectious periods by person. Vertical lines show possible pairs in the selected interval.",ink))
      const totals=range(4,6).map(col=>intervals.slice(0,k+1).reduce((a,v)=>a+v[col],0))
      set(root,"totals",stats(["Susceptible days","Infectious days","Pair-days"].map((label,i)=>
        [label,"+"+row[i+4],totals[i]+" so far",["muted","blue","rust"][i]])))
      stage(root,k,5,"Day "+row[0],messages[k]+` There ${row[2]*row[3]===1?'is one possible pair':'are '+row[2]*row[3]+' possible pairs'} for ${row[1]} ${row[1]===1?"day":"days"}.`)
      set(root,"table",table("Contribution of each interval",["Days","Length","S","I","S-days","I-days","Pair-days"],intervals,k))
    })
  }

  function renewal(root){
    const data=figures.growth
    const options=(values,selected)=>values.map(a=>[a,a+" days",a===selected])
    root.innerHTML=title("Day 15 · Contact rate falls","Two ways to follow reproduction")+
      `<div class="pg-form">${select("Estimation window","days",options([3,7,14],7))}
        ${select("Mean generation interval","mean",options([3,5,7],5))}
        ${select("Simulated conditions","reference",[["off","Hide"],["on","Show"]])}
        ${select("End of follow-up","cutoff",options([20,30,45],45))}</div>`+
      wrap("plot","pg-figure") + scrub(root,7,45,22,"Final day of estimation window") +
      wrap("values","pg-stats")+wrap("notes","pg-stage")+
      wrap("key")+
      details("table","Inspect estimates and cohort counts")+
      `<div class="pg-small pg-line">Eight infections at entry contribute to pressure from day zero. New episode counts and the cohort averages start after entry. Each window estimates one constant R.</div>`
    const yMax=Math.ceil(Math.max(2,...Object.values(data.windows).flat().map(v=>v.upper),...Object.values(data.cohorts).flat().map(v=>v.r||0)))
    const nMax=Math.max(...data.cases.map((v,i)=>v+data.imports[i]),1)
    function draw(){
      const width=+val(root,"days"), mean=+val(root,"mean")
      const end=+val(root,"cutoff")
      const series=data.windows[width+"-"+mean].filter(row=>row.endday<=end)
      const cohorts=data.cohorts[end]
      const compare=val(root,"reference")==="on"
      const key=[["■","muted","Local"],["━","blue","Instantaneous estimate"],["▰","blue","95% interval"],["■","rust","Imported"],["◆","teal","Realized cohort mean"]]
      if(compare)key.push(["┄","purple","Transmission potential under simulated conditions"])
      set(root,"key",legend(key))
      const input=el(root,"cursor")
      input.min=width
      input.max=end
      const day=+input.value
      const current=series[day-width]
      const cohort=cohorts.find(r=>r.left<day&&r.right>=day)
      set(root,"readout","Day "+day)
      input.setAttribute("aria-valuetext","Day "+day)
      const W=wChart(root), X=t=>37+(W-55)*t/45, left=X(0), right=X(45)
      const Y=r=>294-r*141/yMax, C=r=>433-r*89/yMax
      let ink=rect(X(day-width),35,X(day)-X(day-width),263,"paper")+
        rect(X(cohort.left),343,X(cohort.right)-X(cohort.left),95,"paper")+
        text(4,19,"New episodes per day","start","label")+
        text(4,136,"Instantaneous R","start","label")+
        text(4,326,"Direct recipients per episode","start","label")
      ink+=text(left-7,47,nMax,"end","note")+text(left-7,107,"0","end","note")
      for(const level of [0,1,yMax]){
        for(const f of [Y,C]){
          ink+=line(left,f(level),right,f(level),level===1?"axis":"rule",1.2,level===1?'stroke-dasharray="4 4"':"")
          ink+=text(left-7,f(level)+4,level,"end","note")
        }
      }
      if(end<45) {
        const tag=right-X(end)>109 ? "No later data" : "End"
        for(const [lo,hi] of [[35,104],[150,294],[341,433]]){
          ink+=rect(X(end),lo,right-X(end),hi-lo,"paper")
          ink+=line(X(end),lo,X(end),hi,"muted",1.2)
          ink+=text((X(end)+right)/2,(lo+hi)/2+4,tag,"middle","note")
        }
      }
      data.cases.slice(0,end).forEach((n,i)=>{
        const u=62/nMax, x=X(i)+.45, bar=X(1)-left-.9
        ink+=rect(x,104-n*u,bar,n*u,"muted")+rect(x,104-(n+data.imports[i])*u,bar,data.imports[i]*u,"rust")
      })
      const points=key=>series.map(r=>[X(r.endday),Y(r[key])])
      ink+=`<polygon fill="var(--blue)" opacity=".16" points="${points("upper").concat(points("lower").reverse()).map(v=>v.join(",")).join(" ")}"/>`
      ink+=curve(points("rt"))
      ink+=line(left,104,X(end),104)
      for (const [lo,hi] of [[35,104],[150,294],[341,433]]) {
        ink+=line(X(15),lo,X(15),hi,"rust",1.6,'stroke-dasharray="5 4"')
      }
      if(compare) {
        const profile=data.potential.slice(0,end+1).map((r,d)=>[X(d),Y(r)])
        // Show both sides of the programmed change at the same date.
        profile.splice(15,0,[X(15),Y(data.potential[0]*data.susceptible[15]/data.susceptible[0])])
        ink+=curve(profile,"purple",2.3,'stroke-dasharray="8 4"')
        ink+=rect(X(day)-3,Y(data.potential[day])-3,6,6,"purple")
      }
      ink+=line(X(day),34,X(day),105,"ink",1.5)+line(X(day),150,X(day),294,"ink",1.5)+
        line(X(day),Y(current.lower),X(day),Y(current.upper),"blue",1.6)+dot(X(day),Y(current.rt),5)
      for(const v of cohorts){
        if(v.r==null) {
          ink+=text(X(v.left+2.5),C(0)-7,"—","middle","note")
          continue
        }
        const cx=X((v.left+v.right)/2), cy=C(v.r)
        ink+=line(X(v.left)+2,cy,X(v.right)-2,cy,"teal",2.2)
        ink+=rect(cx-4,cy-4,8,8,"teal",`transform="rotate(45 ${cx} ${cy})"`)
        if(v.active>0) ink+=dot(cx,cy,8,"panel",'stroke="var(--teal)" stroke-width="1.5" fill-opacity="0"')
      }
      for(const i of range(0,45,W<450? 15:5)) ink+=text(X(i),455,i,"middle","note")
      ink+=text((left+right)/2,478,"Day of follow-up","middle","note")
      set(root,"plot",svg(W,481,`Incidence and reproduction. Estimated R for day ${day} is ${show(current.rt)}. The dashed orange line falls on day 15. Follow-up ends on day ${end}.`,ink))
      const currentValues=[
        ["R over days "+(day-width+1)+"–"+day,show(current.rt),"95% interval "+show(current.lower)+" to "+show(current.upper)],
        ["Cohort days "+(cohort.left+1)+"–"+cohort.right,show(cohort.r),cohort.children+" direct "+(cohort.children===1?"recipient":"recipients")+" from "+cohort.cases+(cohort.cases===1?" episode":" episodes"),"teal"]]
      if(compare)currentValues.push(["At day "+day,show(data.potential[day]),data.susceptible[day]+" people susceptible","purple"])
      set(root,"values",stats(currentValues))
      const span = day<15 ? "The estimation window ends before contacts decrease." :
        day===15 ? "The window ends exactly as contacts decrease. The estimate uses the preceding days." :
        day-width<15 ? "This window spans both contact rates." :
        "The entire estimation window follows the drop in contacts."
      const late = cohort.cases===0 ? "The cohort is empty." : (cohort.active===0 ?
        `All infectious periods in this cohort have ended by day ${end}.` :
        `On day ${end}, ${cohort.active} of the ${cohort.cases} episodes in this cohort ${cohort.active===1?"is":"are"} still active. Later transmissions are unknown.`)
      const reference=compare ? " The dashed curve uses the contact rate and susceptible count at each date, with five days of infectiousness on average." : ""
      set(root,"notes",span+reference+" "+late+(cohorts.some(r=>r.active>0) ?
        " A ring around a diamond marks unfinished follow-up." : ""))
      set(root,"table",table("Instantaneous estimates by window end",["End day","Mean R","Lower","Upper"],
        series.map(r=>[r.endday,show(r.rt),show(r.lower),show(r.upper)]),day-width)+
        (compare ? table("Simulated conditions at each date",["Day","Susceptible","Transmission potential"],
          data.potential.slice(0,end+1).map((r,i)=>[i,data.susceptible[i],show(r)]),day) : "")+
        table("Offspring by acquisition cohort through day "+end,["Days","Episodes","Recipients","Active","Mean"],
          cohorts.map(r=>[(r.left+1)+"–"+r.right,r.cases,r.children,r.active,show(r.r)]),cohorts.indexOf(cohort)))
    }
    el(root,"plot").onclick=e=>{
      const rect=el(root,"plot").getBoundingClientRect()
      const pos=Math.round(((e.clientX-rect.left)-37)/(rect.width-55)*45)
      el(root,"cursor").value=Math.min(+val(root,"cutoff"),Math.max(+val(root,"days"),pos))
      el(root,"cursor").dispatchEvent(new Event("input",{bubbles:true}))
    }
    animateCursor(root,draw,470)
  }

  // Each example starts from the same history. Julia stores both complete
  // endpoints. Only the highlights and explanatory layers are animated.
  const descriptions={
    shift:["Shift one event","ShiftEventTime(1.2)",
      "How precisely can we date C's first acquisition?",
      "Take a Normal step from C's current acquisition date. Its parent and recovery date stay fixed.",
      "Check the new waiting times and jump rates. Metropolis–Hastings can keep the old date even if the new history is possible.",
      "This local change is useful inside a narrow window. A tight chain of transmissions can leave very little room."],
    time:["Draw a conditional date","EventTimeGibbs()",
      "How can C move further than one small step?",
      "Hold the other events and parents fixed. Split possible dates at every change in risk or test evidence.",
      "Choose a region according to its integrated probability, then draw the time inside it.",
      "For this model with visits the date is a Gibbs draw. Genetic evidence or a nonlinear reporting density would require a correction."],
    linked:["Move linked episodes","LinkedShift(1.75)",
      "Could B and C both have been infectious earlier or later?",
      "Select their link. Include the recovery dates that belong to the two episodes.",
      "Shift the selected episodes by one common amount. Their internal gaps stay unchanged. A's second episode must still have an infectious parent.",
      "The acceptance ratio includes the allowable shift range in each direction. Check every link after the shift. Use a separate move to change gaps."],
    translate:["Translate two starts","PairTimeMove(:translate; linked=true, pair=(2,3), width=2.0)",
      "Could two acquisition dates move together while their recoveries stay put?",
      "Keep the interval between the two starts. This time the recoveries are outside the move.",
      "Both starts move by the same amount. The other parents are drawn again and can stay the same.",
      "Moving starts alone changes the infectious durations. Compare this with a linked shift of complete episodes."],
    gap:["Change the signed gap","PairTimeMove(:gap; linked=true, pair=(2,3), width=2.0)",
      "Could C actually have come first?",
      "Keep the midpoint of B and C's acquisitions fixed. The signed gap is C's date minus B's.",
      "Move the starts in opposite directions. Here the gap crosses zero and the direct link switches direction.",
      "Check the new durations, sources and proposal probabilities. A separate translation can move the midpoint."],
    reverse:["Reverse a transmission","ReverseTransmission(pair=(2,3))",
      "Could A have infected C, and C then infected B?",
      "Exchange the acquisition times of B and C. Move the rest of each episode by its own time change.",
      "C inherits the link from A. B still has to be infectious when A's next episode begins.",
      "This reversal changes both order and source. A latent period or a positive test at a fixed time could prevent it."],
    parent:["Redraw a parent","ResampleSources()",
      "Was B the only possible source of C's infection?",
      "Keep all dates fixed. At C's acquisition, A and B both contribute risk. There is also a small external rate.",
      "Draw all the parents again. Here C's parent changes from B to A.",
      "Rate fractions suffice here. With sequence evidence, one parent at a time can be drawn conditional on all other links and the sequences."],
    subtree:["Reattach a subtree","SubtreeMove()",
      "Could B's infection have come from outside the roster?",
      "Select B's incoming edge. Both C and the second episode in A descend from B.",
      "B gets an outside source. The links to C and A's second episode stay the same.",
      "Reattaching a subtree can change many people's shared ancestry. Its members need not form a separate branch of the genealogy."],
    genetic:["Move a subtree with sample evidence","SubtreeMove(width=1.2)",
      "Can we change the attachment and the dates while retaining the sample times?",
      "Select the subtree rooted at B. Four dated samples stay attached to their hosts. A has one sample in each episode.",
      "Shift B's episode with all its descendants and change B's source. Rebuild the genealogy and check the sample assignments.",
      "The sequence likelihood changes even though the alignment is unchanged. For this demonstration introductions share a common ancestor on day zero."],
    temporary:["Use parents temporarily","WithSources(ReverseTransmission(pair=(2,3)))",
      "How can a conventional ILM reverse a likely pair without saving links?",
      "Draw a compatible network from the rates. In this example the two episodes are directly linked in the temporary network.",
      "Run a joint reversal on that network. After the operation, integrate out the links again.",
      "The accepted state stores the new dates. Its target score sums over possible parents. Drawing temporary links requires rates for individual sources."],
    swap:["Exchange two complete paths","SwapPaths()",
      "Might the same two paths belong to different people?",
      "Choose two people. Each keeps their own test results and covariates.",
      "Give B the history of C and vice versa. Recheck both paths and their effect on everyone else's risk.",
      "Similar observation windows can make this exchange possible. Strong individual evidence may rule it out."],
    forward:["Propose a hidden episode","ResamplePath()",
      "Could D have had an infection and recovered between negative tests?",
      "Simulate D's full path from the exposure due to the other people. This proposal leaves the test results for the acceptance calculation.",
      "An acquisition and a recovery occur between the visits. D may also affect the rates of the other people.",
      "The full ratio accounts for visits, other people's risks and the proposal in both directions. Forward simulation can waste many attempts when dates are tightly constrained."],
    conditional:["Condition a whole path","ConditionalPath(4)",
      "How can D's two negative tests guide the new dates?",
      "Draw extra possible jump times. At each candidate state, account for both test results and what happened to other people.",
      "Sample the intermediate states backwards. Removing artificial self-transitions leaves a complete path, here with a previously unseen episode.",
      "This is a Gibbs update with this visit model. The two negative visits still allow an infection in between. Other kinds of evidence can require a correction."],
    invalid:["Try an impossible link","retime(history, 4, 1.5)",
      "What breaks if A recovered before infecting B?",
      "Hold all sources fixed. Move the first recovery in A to day 1.5.",
      "At day 2 the model still allows an introduction into B. The retained source, A's first episode, is already over. Its conditional probability is zero.",
      "Reject the proposed edit. A valid joint move could also change B's parent. This counterexample was constructed by hand and checked with replay."]
  }
  function moves(root){
    const data=figures.paths
    const names=["A","B","C","D"]
    const id=root.dataset.start||"reverse"
    const options=Object.entries(descriptions).map(([k,row])=>[k,row[0],k===id])
    root.innerHTML=`<div class="pg-row"><div class="pg-upper" data-part="family"></div>${wrap("number","pg-small")}</div>
      <div class="pg-form">${select("Explore a move","move",options)}</div>`+
      wrap("question","pg-head")+wrap("command","pg-command")+wrap("plot","pg-figure")+
      wrap("key")+steps()+wrap("values","pg-stats")+
      details("events","Read the dates and sources")+details("scores","Compare the score contributions")+
      `<div class="pg-small pg-line">Each example shows a selected result from the same starting dates. Captions explain the calculation. Arrows join infection episodes.</div>`
    const current = () => val(root,"move")
    const draw=(k)=>{
      const key=current(), [,call,q,...captions]=descriptions[key]
      const {before,after,family,attempt}=data.moves[key]
      const invalid=key==="invalid", rejected=invalid&&k===3
      const focus=k===1
      const changed=k>1&&!rejected
      const frame=changed?after:before, rows=frame.episodes, old=before.episodes
      const linked=family!=="ILM", genetic=family==="PhyloILM"
      set(root,"family",family+" · "+(genetic?"Dates, links and samples":linked?"Retained links":"Target sums over sources"))
      set(root,"number",invalid?"Counterexample":"Selected outcome")
      set(root,"command",call)
      set(root,"question",q)
      const W=wChart(root), X=t=>29+(W-46)*t/12, Y=i=>34+(i-1)*53
      let ink=""
      for(let t=0;t<=12;t+=W<540?2:1) ink+=line(X(t),10,X(t),214)+text(X(t),233,t,"middle","note")
      for(let i=1;i<=4;i++) {
        ink+=text(7,Y(i)+4,names[i-1],"start","label")+line(X(0),Y(i),X(12),Y(i),"axis",1.6,'stroke-dasharray="3 4"')
      }
      const changedRow=(a,list)=>!list.some(b=>a.person===b.person&&a.start===b.start&&a.stop===b.stop&&a.parent===b.parent)
      const stop=r=>r.stop==null?12:r.stop
      const previous=old.filter(r=>changedRow(r,after.episodes))
      const marked=focus ? previous : changed ? rows.filter(r=>changedRow(r,old)) : []
      // An outline remains visible in greyscale, even for a subpixel duration.
      const outline=(x,end,y)=>rect(x-8,y-12,end-x+16,24,"panel",
        `rx="6" stroke="var(--${focus?"rust":"teal"})" stroke-width="1.6" fill-opacity="0"`)
      if(changed) for(const r of previous)
        ink+=line(X(r.start),Y(r.person)+18,X(stop(r)),Y(r.person)+18,"axis",3.4,'stroke-dasharray="5 4"')
      if(focus&&["forward","conditional"].includes(key)) ink+=outline(X(0),X(12),Y(4))
      for(const r of rows) {
        const x=X(r.start), y=Y(r.person), end=X(stop(r))
        if(marked.includes(r)) ink+=outline(x,end,y)
        const fresh=changed&&marked.includes(r)
        ink+=line(x,y,end,y,fresh?"teal":"blue",8,fresh?'class="pg-appear"':"")+
          dot(x,y,5,fresh?"teal":"blue")
        if(r.stop!=null) ink+=line(end,y-7,end,y+7,"ink",2.2)
      }
      if(linked) for(const r of rows) {
        const x=X(r.start), y=Y(r.person)
        if(!r.parent) {
          ink+=`<path d="M ${x-6} ${y} l 6 -7 6 7 -6 7 Z" fill="var(--panel)" stroke="var(--rust)" stroke-width="2.5"/>`
          continue
        }
        const parent=rows.find(s=>s.id===r.parent)
        const from=Y(parent.person), dir=y>from?1:-1
        const valid=parent.start<r.start&&stop(parent)>=r.start
        const colour=valid?"ink":"rust"
        const fresh=changed&&marked.includes(r)
        // Offset overlapping generations slightly toward empty space.
        const mid=(from+y)/2, shift=Math.abs(from-y)>60?12:0
        ink+=`<path d="M ${x} ${from} Q ${x+shift} ${mid}, ${x} ${y-dir*9}" stroke="var(--panel)" stroke-width="4.8" fill="none"/>`
        ink+=`<path d="M ${x} ${from} Q ${x+shift} ${mid}, ${x} ${y-dir*9}" stroke="var(--${colour})" stroke-width="2" fill="none" ${fresh&&valid?'class="pg-draw"':""} ${valid?"":'stroke-dasharray="3 3"'}/>`+
          dot(x,from,3.5,colour)+`<path d="M ${x} ${y-dir*5} l -5 ${-dir*9} h 10 Z" fill="var(--${colour})"/>`
        if(!valid) ink+=text(x+8,mid+5,"×","start","label")
      }
      for(const [person,t] of data.tests) {
        const x=X(t), y=Y(person)-13
        ink+=dot(x,y,6.4,"panel",'stroke="var(--purple)" stroke-width="1.8"')+line(x-3.5,y,x+3.5,y,"purple",2)
      }
      if(genetic) for(const [person,t] of data.samples) ink+=rect(X(t)-4,Y(person)-4,8,8,"panel",'stroke="var(--ink)" stroke-width="1.5"')
      const when=rejected?"Accepted state restored":changed?(invalid?"Invalid proposal":"New state"):"Starting state"
      ink+=text((X(0)+X(12))/2,254,when+" · Days since entry","middle","note")
      set(root,"plot",svg(W,260,when+". Each thick segment is one infectious episode. Full dates in the table.",ink))
      set(root,"key",legend([["━","blue","Infectious"],["┅","axis","Susceptible"],["⊖","purple","Negative test"],
        ...(linked?[["↓","ink","Parent to child"],["◇","rust","Outside"]]:[]),
        ...(genetic?[["□","ink","Sample"]]:[]),
        ...(focus?[["▭","rust","Selected"]]:[]),
        ...(changed?[["▭","teal","Changed episode"]]:[]),
        ...(changed&&previous.length?[["┅","axis","Previous episode below"]]:[])]))
      const heading=["Starting state","Select parts to change",invalid?"Check the proposed link":"Score the proposed state",rejected?"Original state restored":"New state retained"][k]
      stage(root,k,4,heading,k===0?"An <code>EpidemicState</code> holds one possible history, any retained links and its parameters. Here A has two episodes. B acquires infection on day 2 and C on day 3.25. D’s negative tests are fixed evidence used to score the state.":captions[k-1])
      const score=frame.score
      set(root,"values",stats([
        ["Acquisitions",rows.length,"Across four people"],
        ["B before C",rows.find(r=>r.person===2).start<rows.find(r=>r.person===3).start?"Yes":"No","First acquisitions","teal"],
        ["Log target",score.total==null?"−∞":show(score.total),score.total==null?"Impossible link":"All score terms",score.total==null?"rust":"purple"]
      ]))
      const name=e=>names[e.person-1]+" "+(1+rows.filter(v=>v.person===e.person&&v.start<e.start).length)
      const label=r=>marked.includes(r) ? name(r)+(focus?" (selected)":" (changed)") : name(r)
      set(root,"events",table(when,["Episode","Acquired","Recovered","Parent"],rows.map(r=>[label(r),show(r.start),r.stop==null?"After day 12":show(r.stop),linked?(r.parent?name(rows.find(v=>v.id===r.parent)):"Outside"):"Summed over"])))
      const scores=["epidemic","observation","source","genetic","prior","total"]
      const labels=["Epidemic","Tests","Source","Sequences","Prior","Total"]
      const format=x=>x==null?"−∞":show(x,3)
      set(root,"scores",table("Log densities and probabilities",["Term","Before","Displayed"],
        scores.map((s,j)=>[labels[j],format(before.score[s]),format(score[s])]))+
        `<div class="pg-small"><code>replay(fit, state)</code> checks each contribution from scratch. Their sum is <code>logtarget(fit, state)</code> with full sequence weight. The parameters are fixed. A term outside this model contributes zero. Proposal probabilities belong in the acceptance calculation. A lower target score can still be accepted. ${
          attempt? "The illustration uses attempt "+attempt+" from repeated updates at this starting point. This tells us nothing about the long-run acceptance rate." : "The attempted source link is impossible."}</div>`)
    }
    const reset=walk(root,4,draw,3700)
    el(root,"move").onchange=reset
  }

  function rates(root){
    root.innerHTML=title("One recovery rate · Three updates","How can we draw the next rate?")+
      `<div class="pg-form">${select("Method","method",[["mh","Gaussian random walk"],["slice","Slice sampling"],["gamma","Direct Gamma draw"]])}
      ${select("Proposal standard deviation","width",[[0.025,"0.025"],[0.16,"0.16",true],[0.6,"0.60"]])}</div>`+
      wrap("plot","pg-figure")+wrap("key")+steps()+wrap("numbers","pg-stats")+
      details("density","See the density and chosen random numbers")
    const start=0.18
    // Gamma(5, 1/12) in shape and scale. Normalize the peak for plotting.
    const conditional=x=>(3*x)**4*Math.exp(4-12*x)
    function cdf(x){
      const z=12*x
      return 1-Math.exp(-z)*(1+z+z**2/2+z**3/6+z**4/24)
    }
    function solve(f,lo,hi,target){
      const rising=f(lo)<f(hi)
      for(let i=0;i<56;i++){
        const mid=(lo+hi)/2
        if ((f(mid)<target)===rising) lo=mid
        else hi=mid
      }
      return (lo+hi)/2
    }
    const level=conditional(start)*.52
    const a=solve(conditional,0,1/3,level), b=solve(conditional,1/3,3,level)
    const refresh=walk(root,4,k=>{
      const method=val(root,"method")
      const gamma=method==="gamma", slice=method==="slice", walkMode=method==="mh"
      el(root,"width").disabled=!walkMode
      const width=+val(root,"width")
      const proposed=gamma?solve(cdf,0,3,0.68):slice?a+0.68*(b-a):start+1.7*width
      const probability=Math.min(1,conditional(proposed)/conditional(start))
      const accepted=!walkMode||probability>.42
      const value=k===0||k===3&&!accepted?start:proposed
      const W=wChart(root), endX=1.25, X=t=>22+(W-44)*t/endX, Y=y=>190-157*y
      let ink=line(X(0),Y(0),X(endX),Y(0),"axis")
      for(const tick of [0,.25,.5,.75,1,1.25]) ink+=line(X(tick),190,X(tick),195,"axis")+text(X(tick),211,tick,"middle","note")
      ink+=text(W/2,236,"Recovery rate per infectious day","middle","note")
      const pts=range(0,250).map(i=>[X(i/200),Y(conditional(i/200))])
      if(k>=1&&gamma) {
        ink+=`<polygon points="${X(0)},190 ${pts.filter(p=>p[0]<X(proposed)).map(p=>p.join(",")).join(" ")} ${X(proposed)},${Y(conditional(proposed))} ${X(proposed)},190" fill="var(--wash)"/>`
        ink+=text(X(proposed)+8,Y(conditional(proposed))-8,"68% below","start","label")
      }
      if(k>=1&&slice) {
        ink+=rect(X(a),Y(level),X(b)-X(a),190-Y(level),"wash")+
          line(X(0),Y(level),X(endX),Y(level),"teal",1.5,'stroke-dasharray="3 3"')+
          line(X(a),Y(level),X(b),Y(level),"teal",5)
      }
      if(k>=1&&walkMode){
        ink+=curve(range(0,250).map(i=>[X(i/200),Y(Math.exp(-0.5*((i/200-start)/width)**2))]),
                   "purple",1.75,'stroke-dasharray="5 3"')
      }
      ink+=curve(pts)
      ink+=line(X(start),Y(0),X(start),Y(conditional(start)),"ink",1.7)+
        dot(X(start),Y(conditional(start)),5,"panel",'stroke="var(--ink)" stroke-width="2"')
      if(k>=2) {
        const x=X(proposed), y=Y(conditional(proposed))
        ink+=line(x,190,x,y,accepted?"teal":"rust",1.5)
        if(accepted) ink+=dot(x,y,5.5,"teal",'class="pg-appear"')
        else ink+=line(x-5,y-5,x+5,y+5,"rust",3)+line(x-5,y+5,x+5,y-5,"rust",3)
      }
      set(root,"plot",svg(W,241,"Conditional density of the recovery rate, current value 0.18 per infectious day",ink))
      set(root,"key",legend([["━","blue","Conditional density"],["○","ink","Current rate"],
        ...(walkMode?[["┅","purple","Proposal shape"]]:[]),
        ...(slice?[["▬","teal","Eligible rates"]]:[]),
        ...(k>=2?[[accepted?"●":"×",accepted?"teal":"rust",accepted?"New draw":"Rejected"]]:[])]))
      const sequence = [
        ["Start at 0.18","Three recoveries and ten infectious days give this blue curve with a Gamma prior of shape 2 and scale 0.5. The rate is positive."],
        ...(gamma?[
          ["Recognize the distribution","The prior and the recovery likelihood combine into another Gamma distribution. Use its cumulative probability."],
          ["Draw directly","A uniform number of 0.68 gives the rate with 68% probability below it."],
          ["Keep the conditional draw","No scale needs tuning. The next update must use the new rate. Extra dependence on the rate could invalidate this shortcut."]
        ]:slice?[
          ["Choose a height","Draw a height uniformly below the curve at the current rate. All rates with density above that height are candidates."],
          ["Choose inside the slice","For this single-peaked curve we can solve for the two ends. Draw uniformly between them."],
          ["Keep the new draw","General slice methods use extra density evaluations to find and shrink an interval. They can work when the conditional distribution has no familiar form."]
        ]:[
          ["Choose a width","The dashed curve is a symmetric Normal proposal centred on 0.18. Only positive rates have support. A negative proposal would be rejected. We scale both curves to the same peak for display."],
          ["Test the candidate",`Propose ${show(proposed,3)}. The conditional density ratio gives acceptance probability ${frac(probability)}. Compare it with the uniform number 0.42.`],
          [accepted?"Accept the candidate":"Retain the old rate",width<0.1?"Small steps can be accepted often while exploring slowly.":accepted?"An accepted proposal can change the rate substantially.":"Wide proposals often land at implausible rates. Rejected steps still contribute a draw."]
        ])
      ]
      stage(root,k,4,...sequence[k])
      set(root,"numbers",stats([
        ["Starting rate",show(start)],["Proposed",k>=2?show(proposed,3):missing,"","purple"],
        ["Next rate",k===3?show(value,3):missing,"",accepted?"teal":"rust"]]))
      set(root,"density",`<div class="pg-info">With a Gamma prior of shape 2 and scale 0.5, the posterior density is proportional to
        <i>r</i><sup>4</sup> exp(−12<i>r</i>) for positive <i>r</i>. The conditional mean is 5/12.
        We use fixed example numbers to compare calculations. The random walk uses a standard Normal draw of 1.7 and a uniform draw of 0.42.
        The slice height is 52% of the starting density. Its horizontal draw and the Gamma quantile both use 0.68.</div>`)
    })
    root.onchange=refresh
  }

  // Two states are enough for the filtering calculation. The no-acquisition
  // path also has a simple closed-form weight, allowing us to report "ever".
  function pair(sensitivity, strength, k) {
    const end=Math.log(4), visit=end/3, u=0.6762752085397787
    const I=k?1-sensitivity:1, S=k ? .9 : 1
    const jump=k>=3?[.5,.5+strength]:[1,1]
    const obs=[S,I], eye=[1,1], start=[1,0], sum=x=>x[0]+x[1]
    const mul=(a,b)=>a.map((v,i)=>v*b[i])
    const times=[0,visit,u,end]
    const mark=[eye,obs,jump,obs]
    // Exponential of [-a a; b -b-c] times the interval length. Removing
    // the constant contribution to B's survival leaves only c in state I.
    function interval(i,t,reverse=false){
      const a=.5+(i>=2?strength:0), b=.5, c=i<2&&k>=2?strength:0
      const centre=-(a+b+c)/2, diff=(-a+b+c)/2
      const r=Math.sqrt(diff*diff+a*b)
      const p=Math.exp(centre*t), q=Math.cosh(r*t), z=Math.sinh(r*t)/r
      return v=>[p*((q+diff*z)*v[0]+(reverse?a:b)*z*v[1]),
                 p*((q-diff*z)*v[1]+(reverse?b:a)*z*v[0])]
    }
    const past=[start], future=[null,null,null,eye]
    for(let i=0;i<3;i++){
      const v=interval(i,times[i+1]-times[i])(past[i])
      past.push(mul(v,mark[i+1]))
    }
    for(let i=2;i>=0;i--){
      future[i]=interval(i,times[i+1]-times[i],true)(mul(mark[i+1],future[i+1]))
    }
    function at(t) {
      const i=t<visit ? 0 : t<u ? 1 : 2
      const l=interval(i,t-times[i])(past[i])
      const r=interval(i,times[i+1]-t,true)(mul(mark[i+1],future[i+1]))
      const weights=mul(l,r)
      return weights[1]/sum(weights)
    }
    const none=Math.exp(-.5*u-(.5+strength)*(end-u))*S*S*jump[0]
    return {at,ever:1-none/sum(past[3]),now:at(end),before:at(u),
            source:at(u)*strength/(.5+strength),end,u,visit}
  }
  function interaction(root){
    root.innerHTML=title("Two people · SIS","Was A infectious when B acquired infection?")+
      `<div class="pg-form">${slider("Sensitivity","sens",0,100,80)}
      ${slider("Rate from an infectious partner","strength",0,30,10)}</div>`+
      wrap("plot","pg-figure")+wrap("key")+steps()+wrap("numbers","pg-stats")+
      details("table","Check how each piece of evidence changes the answer")+
      `<div class="pg-small pg-line">Fixed external and recovery rates of 0.5 per day. Specificity is 90%.
      The middle visit is missing for a reason independent of infection.</div>
      <div class="pg-actions">${button("original","Reset rates and visits")}</div>`
    const draw=k=>{
      const a=+val(root,"sens")/100, b=+val(root,"strength")/10
      set(root,"sensValue",frac(a,0))
      set(root,"strengthValue",show(b,1)+" per day")
      const all=range(0,3).map(i=>pair(a,b,i))
      const {at,before,end,u,visit,now,source,ever}=all[k]
      const W=wChart(root), X=t=>47+(W-80)*t/end, Y=p=>241-143*p
      let ink=text(5,19,"B","start","label")+text(5,56,"A","start","label")+
        line(X(0),15,X(u),15,"axis",2,'stroke-dasharray="4 3"')+line(X(u),15,X(end),15,"blue",7)+
        dot(X(u),15,5,"blue")+line(X(0),52,X(end),52,"axis",1)+
        line(X(u),22,X(u),60,"rust",1.5,'stroke-dasharray="4 3"')+
        line(X(u),96,X(u),244,"rust",1.5,'stroke-dasharray="4 3"')+
        text(5,87,"Chance that A is infectious","start","label")
      for(const t of [visit,2*visit,end]){
        const missing=t===2*visit, active=k&&!missing
        ink+=dot(X(t),52,7,"panel",`stroke="var(--${active?"purple":"axis"})" stroke-width="1.8"`)
        ink+=line(X(t)-4,52,X(t)+4,52,active?"purple":"axis",1.9,missing?'transform="rotate(-50 '+X(t)+' 52)"':"")
      }
      for(const y of [0,.25,.5,.75,1]) ink+=line(X(0),Y(y),X(end),Y(y))+text(39,Y(y)+4,frac(y,0),"end","note")
      for(const f of [0,1,2,3]) ink+=text(X(f*visit),261,["0","T / 3","2T / 3","T"][f],"middle","note")
      const times=range(0,180).map(i=>i/180*end).concat(u).sort((a,b)=>a-b)
      if(k) ink+=curve(times.map(t=>[X(t),Y(all[k-1].at(t))]),"axis",2.2,'stroke-dasharray="4 5"')
      ink+=curve(times.map(t=>[X(t),Y(at(t))]),"blue",3)+dot(X(u),Y(before),5,"rust")+
        text(X(u)+8,Y(before)-9,frac(before,2),"start","label")
      set(root,"plot",svg(W,275,"B acquires infection at day 0.676. A's probability of being infectious just before then is "+frac(before,2),ink))
      set(root,"key",legend([["━","blue","B infectious above, probability for A below"],
        ["⊖","purple","Negative"],["⊘","axis","Missed"],["┊","rust","B's acquisition"],
        ...(k?[["┅","axis","Previous calculation"]]:[])]))
      const material=[
        ["Start with A's incoming risk","Initially both people are susceptible. Once B acquires infection on day 0.676, A is exposed to an additional source. For now ignore A's tests and the likelihood of B's history."],
        ["Use A's two negative tests","Reweight A's possible paths by the probability of each test. Evidence from the end of follow-up also affects what we believe about A earlier."],
        ["Include the waiting time for B",`B stays susceptible until day 0.676. Each day A is infectious before then multiplies B's survival probability by exp(−${show(b,1)}), relative to A being susceptible.`],
        ["Include B's acquisition","B acquires infection at a known time. The rate then is "+show((.5+b)/.5,1)+" times as high if A is infectious. We now have the full conditional probability for A, with B's history fixed."]
      ]
      if(k===1&&a<=.1) material[1][1]+=a===.1?
        " At 10% sensitivity a negative is equally likely in both states.":
        " At this sensitivity a negative is actually more likely when infectious."
      stage(root,k,4,...material[k])
      set(root,"numbers",stats([
        ["A infectious just before B",frac(before,2),"Day 0.676","rust"],
        ["A ever infected",frac(ever,2),"By the final visit"],
        ["A infected B",k===3?frac(source,2):missing,k===3?"Among all possible histories":"Needs the full calculation","teal"]
      ]))
      set(root,"table",table("Chance A is infectious before B acquires and at the end",["Calculation","Before B","At T","Ever by T"],
        all.map((r,i)=>[["Incoming risk","Add tests","Add waiting","Add the jump"][i],frac(r.before,3),frac(r.now,3),frac(r.ever,3)]),k)+
        `<div class="pg-help">Only the final row uses all the evidence. Each curve averages over possible paths with evidence from the whole interval. When A is infectious at the jump, the chance that A infected B is ${frac(b/(.5+b),2)}.</div>`)
    }
    const reset=walk(root,4,draw,5200)
    // Keep the selected stage when changing an assumption.
    root.addEventListener("input",reset.refresh)
    el(root,"original").onclick=()=>{
      el(root,"sens").value=80
      el(root,"strength").value=10
      reset()
    }
  }

  function order(root){
    root.innerHTML=title("Three people · Two unordered dates","How long will the chain remember who came first?")+
      `<div class="pg-form">${slider("Rate from the earlier case","tie",1,199,99)}</div>`+
      wrap("network","pg-figure")+
      wrap("plot","pg-figure")+legend([["━","blue","Redraw one part at a time"],["┅","teal","Also allow reversals"],["··","muted","Target of 50%"]])+
      scrub(root,0,200,20,"Number of sweeps")+
      wrap("values","pg-stats")+wrap("notice","pg-stage")+
      `<div class="pg-actions">${button("initial","Start with A first") }${button("advance","One more sweep") }${button("preset","Set rate to 99")}</div>`+
      details("weights","See the four possibilities and the calculation")
    function draw(){
      const b=+val(root,"tie"), p=b/(1+b), q=(1-p)/2, n=+val(root,"cursor")
      set(root,"tieValue",b+" times the rate from C")
      set(root,"readout",n+(n===1?" sweep":" sweeps"))
      el(root,"cursor").setAttribute("aria-valuetext",n+" sweeps")
      const W=wChart(root), compact=W<435
      const local=n=>.5+.5*p**n, joint=n=>n===0?1:.5
      const X=i=>46+(W-64)*i/200, Y=u=>165-125*(u-.5)/.5
      const brand=(x,y,mark,col)=>dot(x,y,15,"panel",`stroke="var(--${col})" stroke-width="2.3"`)+text(x,y+5,mark,"middle","label")
      const edge=(x1,x2,y,col)=>{
        const sign=x1<x2?1:-1
        return line(x1+17*sign,y,x2-19*sign,y,col,2)+
          `<path d="M ${x2-17*sign} ${y} l ${-8*sign} -5 v10 Z" fill="var(--${col})"/>`
      }
      let network=""
      for(const [i,col,name] of [[0,"blue","A then B"],[1,"teal","B then A"]]){
        const cx=compact?W/2:(i*2+1)*W/4, y=compact?56+96*i:56
        const d=Math.min(81,W/(compact?3.5:7))
        network+=text(cx,y-32,name,"middle","label")+
          edge(cx-d,cx,y,col)+edge(cx,cx+d,y,col)+
          brand(cx-d,y,"C",col)+brand(cx,y,i?"B":"A",col)+brand(cx+d,y,i?"A":"B",col)+
          text(cx,y+34,frac(p/2,2)+" of all histories","middle","note")
      }
      set(root,"network",svg(W,compact?194:100,"C infects A who infects B, or C infects B who infects A. These directions have equal probability.",network))
      let ink=text(3,17,"Probability that A came first","start","label")
      for(const v of [.5,.75,1]) ink+=line(X(0),Y(v),X(200),Y(v),v===.5?"axis":"rule",1.3,v===.5?'stroke-dasharray="2 4"':"")+
        text(39,Y(v)+4,frac(v,0),"end","note")
      for(const i of range(0,200,50)) ink+=text(X(i),187,i,"middle","note")
      ink+=text((X(0)+X(200))/2,209,"Sweeps from the same start","middle","note")
      for(const [value,col,style] of [[local,"blue",""],[joint,"teal",'stroke-dasharray="6 5"']]){
        ink+=curve(range(0,200).map(i=>[X(i),Y(value(i))]),col,2.7,style)
      }
      ink+=line(X(n),32,X(n),174,"ink",1.2)+dot(X(n),Y(local(n)),5,"blue")+
        rect(X(n)-4,Y(joint(n))-4,8,8,"teal")
      set(root,"plot",svg(W,217,"Chance of A preceding B after repeated sweeps that start with A first.",ink))
      set(root,"values",stats([
        ["One part at a time",frac(local(n),2),frac(q,2)+" switch each sweep"],
        ["With reversals",frac(joint(n),2),"50% switch each sweep","teal"]
      ]))
      const textA=n===0?"Start all runs with A first. The data allow either order.":`After ${n} sweeps, ${frac(local(n),2)} of runs updating one part at a time still have A first. This includes runs that switched away and back.`
      set(root,"notice",textA+` Across both orders, the chance of C infecting both people is ${frac(1-p,2)}. Only then can their dates switch while keeping the parents fixed.`)
      set(root,"weights",table("Dates are known, their order is unknown",["Order","Source of A","Source of B","Probability"],[
        ["A first","C","A",frac(p/2,3)],["A first","C","C",frac((1-p)/2,3)],
        ["B first","B","C",frac(p/2,3)],["B first","C","C",frac((1-p)/2,3)]
      ])+
        `<div class="pg-info">C contributes rate 1 to each person. A and B are interchangeable. First redraw the parent of the later case. A direct link has probability <i>p</i> = ${b}/${1+b}.
        If both parents are C, choose the order with a fair coin. Otherwise keep it. The probability of having A first at sweep <i>n</i> is (1 + <i>p</i><sup><i>n</i></sup>)/2.</div>
        <div class="pg-info">The second rule also flips a fair coin to reverse a direct link together with its dates. Each pair of reversed histories has the same probability. One sweep erases the initial order in this symmetric example. This is an exact calculation for these two teaching rules. Pathogen's general moves must also check other dates, observations and links.</div>`)
    }
    function jump(key,value){
      el(root,key).value=value
      el(root,key).dispatchEvent(new Event("input",{bubbles:true}))
    }
    el(root,"initial").onclick=()=>jump("cursor",0)
    el(root,"advance").onclick=()=>jump("cursor",(+val(root,"cursor")+1)%201)
    el(root,"preset").onclick=()=>jump("tie",99)
    animateCursor(root,draw,90)
  }
  function reports(root) {
    root.innerHTML = title("Observation process","What can silence mean?") +
      '<div class="pg-form">' +
      select("After recovery","rule",[["allow","Report still possible"],["stop","Suppress late reports"],["force","Require earlier delay"]]) +
      select("Coverage","gaps",[["full","From onset"],["late","Open after day 1"],["gap","Closed on days 1–2"]]) +
      slider("Attempt a report","detect",0,100,60) + '</div>' +
      wrap("plot","pg-figure") +
      legend([["━","blue","Possible delays"],["┄","teal","Coverage up to cutoff"],["●","rust","Recorded delays"]]) +
      scrub(root,0,40,40,"Surveillance cutoff in tenths of a day") +
      wrap("values","pg-stats") +
      '<div class="pg-stage" aria-live="polite" data-part="explain"></div>' +
      '<div class="pg-actions">'+button("reset","Restore full coverage")+'</div>' +
      details("table","Account for every outcome")
    const draw=()=>{
      const rule=val(root,"rule"), gaps=val(root,"gaps"), attempt=+val(root,"detect")/100
      const end=+val(root,"cursor")/10
      const coverage=(gaps==="late"?[[1,4]]:gaps==="gap"?[[0,1],[2,4]]:[[0,4]])
      const duration=rule==="force"?2:4
      const limit=rule==="allow"?4:2
      const clipped=(to)=>coverage.map(([l,r])=>[l,Math.min(to,r)]).filter(([l,r])=>l<r)
      const covered=clipped(end), observed=clipped(Math.min(end,limit))
      const width=observed.reduce((n,[l,r])=>n+r-l,0)
      const suppressed=attempt*(duration-limit)/duration
      const recorded=attempt*width/duration
      const lost=attempt*(limit-width)/duration
      const w=wChart(root),x=t=>17+(w-34)*t/4,cut=x(end)
      const rows=[
        ["Delay when attempted",[[0,duration]],"blue",""],
        ["Under surveillance",covered,"teal",'stroke-dasharray="7 3"'],
        ["Can be recorded",observed,"rust",'stroke-dasharray="1 10" stroke-linecap="round"']
      ]
      let plot=text(x(0),20,"Onset")+text(x(2),20,"Recovery","middle")+
        line(x(2),31,x(2),221,"axis",1.5,'stroke-dasharray="4 4"')+
        line(cut,27,cut,222,"ink",2)
      rows.forEach(([label,bands,colour,attr],i)=>{
        const y=69+i*62
        plot+=line(x(0),y,x(4),y,"rule",2)
        plot+=rect(x(0),y-37,174,23,"panel")+text(x(0),y-18,label)
        for(const [l,r] of bands) plot+=line(x(l),y,x(r),y,colour,9,attr)
      })
      for(let day=0;day<=4;day++) plot+=text(x(day),235,day,"middle")
      plot+=text(w/2,258,"Days after onset","middle")
      set(root,"plot",svg(w,268,`Recovery is at day 2. Of ${duration} possible days of delay, reports can be recorded for ${width.toFixed(1)}. Surveillance ends at day ${end}.`,plot))
      set(root,"readout","Day "+end.toFixed(1))
      set(root,"detectValue",frac(attempt,0))
      set(root,"values",stats([["Recorded",frac(recorded),"Among all onsets","rust"],
          ["Silent",frac(1-recorded),"Among all onsets","blue"],
          ["Visible delay",width.toFixed(1)+" days","Out of "+duration+" possible","teal"]]))
      const mechanism=rule==="allow"?"The delay can extend past recovery.":
          rule==="stop"?"Half the attempted reports fall after recovery and are suppressed.":
            "Conditioning restricts the delay to the first two days. It doubles the density there."
      set(root,"explain",mechanism+" A report is recorded with probability "+frac(attempt,0)+" × "+width.toFixed(1)+"/"+duration+
          ". "+(lost>1e-10?"Some otherwise detectable reports fall outside coverage.":"Coverage includes every unsuppressed delay."))
      set(root,"table",table("Mutually exclusive outcomes",["Outcome","Probability"],
        [["No report attempted",frac(1-attempt)],["Suppressed by recovery",frac(suppressed)],
         ["Outside surveillance",frac(lost)],["Recorded",frac(recorded)]],3))
    }
    animateCursor(root,draw,185)
    el(root,"reset").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      el(root,"rule").value="allow"; el(root,"gaps").value="full"
      el(root,"detect").value=60; el(root,"cursor").value=40
      draw()
    }
  }
  function coverage(root){
    root.innerHTML = title("Study size and effort","Who has had a chance to change?") +
      '<div class="pg-form">' + slider("Unknown paths","hidden",1,1000,100) +
      slider("Path attempts per sweep","per",1,25,6) + '</div>' +
      wrap("plot","pg-figure") +
      scrub(root,0,200,20,"Number of sweeps") +
      wrap("values","pg-stats") +
      '<div class="pg-stage" aria-live="polite" data-part="explain"></div>' +
      details("table","See expected coverage by sweep")+
      '<details><summary>Set the effort in Julia</summary><p>Use a fitted model with hidden paths on a fixed window. The roster comes from your fit. The controls here set the number of attempts and sweeps.</p><pre class="pg-print" data-part="code"></pre><p>Compare this count with another during a pilot. The result still needs independent checks on longer runs.</p><pre class="pg-print" data-part="pilot"></pre></details>'
    function draw(){
      const n=+val(root,"hidden"), k=+val(root,"per"), m=+val(root,"cursor")
      set(root,"hiddenValue",n)
      set(root,"perValue",k)
      set(root,"readout",m+(m===1?" sweep":" sweeps"))
      el(root,"code").textContent=`plan = sampling_plan(fit, questions...; path_attempts=${k})
iterate!(fit, ${m}, plan)`
      el(root,"pilot").textContent=`pilot = tune_sampler(fit, questions...; path_attempts=(1, ${k===1?6:k}))
display(pilot.timing)`
      const missed=s=>!s?1:k>=n?0:Math.exp(s*Math.log1p(-k/n))
      const first=20*k>=19*n?1:Math.ceil(Math.log(0.05)/Math.log1p(-k/n))
      const w=wChart(root), x=s=>50+(w-70)*s/200, y=f=>171-151*f
      let chart=""
      for(const f of [0,.25,.5,.75,1]){
        chart+=line(x(0),y(f),x(200),y(f))+text(43,y(f)+5,frac(f,0),"end")
      }
      for(const s of [0,50,100,150,200]) chart+=text(x(s),193,s,"middle")
      chart+=text(w/2,217,"Sweeps","middle")+line(x(0),y(.95),x(200),y(.95),"axis",1,'stroke-dasharray="4 4"')
      chart+=curve(range(0,200).map(s=>[x(s),y(1-missed(s))]),"blue",3)
      chart+=line(x(m),y(0),x(m),y(1),"ink",1.5)+dot(x(m),y(1-missed(m)),6,"rust")
      set(root,"plot",svg(w,225,"Expected fraction selected at least once rises to "+frac(1-missed(m))+" by sweep "+m+". Dashed line at 95%.",chart))
      set(root,"values",stats([["Tried at least once",frac(1-missed(m)),"Expected share","blue"],
         ["Still untouched",show(n*missed(m),2),"Expected number of people","rust"],
         ["Attempts per person",show(k*m/n,2),"On average","teal"]]))
      set(root,"explain",`With ${n} hidden path${n===1?"":"s"} and ${k} random attempt${k===1?"":"s"} per sweep, reaching 95% <strong>average</strong> coverage takes ${first} sweep${first===1?"":"s"}. The move visits ${Math.min(k,n)} distinct ${Math.min(k,n)===1?"person":"people"} per sweep. An attempt can return the same path. Monitor changes and agreement between chains as well.`)
      set(root,"table",table("Visiting people in a fresh random order each sweep",["Sweep","Attempted at least once","Expected untouched"],
        [...new Set([1,5,10,20,50,100,200,m,first])].sort((a,b)=>a-b).map(s=>[s,frac(1-missed(s)),show(n*missed(s),2)])))
    }
    animateCursor(root,draw,80)
  }
  // An auxiliary grid conditional on the current path. This tiny example
  // sums all eight paths. ConditionalPath uses a forward and backward pass.
  function bridge(root) {
    root.innerHTML = title("One continuous-time path","Which jumps should we keep?")+
      '<div class="pg-form">'+select("Test on day 4","result",[["neg","Negative"],["pos","Positive"],["none","Missed"]])+
      slider("Extra rate from A","rho",0,20,10)+slider("Draw percentile","quantile",1,99,55)+'</div>'+
      wrap("plot","pg-figure")+legend([["┄","axis","Susceptible"],["━","blue","Infectious"],["●","rust","State change"]])+
      steps()+wrap("values","pg-stats")+details("table","Inspect all eight possibilities")
    const times=[0,.5,1.2,3,4]
    function candidates(k,b,result) {
      const paths=range(0,7).map(i=>{
        const bits=i.toString(2).padStart(3,"0"), states=[0,...Array.from(bits,Number)]
        const label=bits.replaceAll("0","S").replaceAll("1","I")
        const jumps=states.slice(1).filter((s,j)=>s!==states[j]).length
        const days=states.reduce((t,s,j)=>t+s*(times[j+1]-times[j]),0)
        const prior=.4**jumps * .6**(3-jumps)
        const jump=.5+b*states[3]
        const survival=Math.exp(-b*days)
        const test=result==="none"?1:result==="pos"?(states[3] ? .8:.1):(states[3] ? .2:.9)
        const weight=prior*(k>=1?survival:1)*(k>=2?jump:1)*(k>=3?test:1)
        return {states,label,jumps,days,prior,survival,jump,test,weight}
      })
      const sum=paths.reduce((t,row)=>t+row.weight,0)
      paths.forEach(row=>row.prob=row.weight/sum)
      return paths
    }
    const reset=walk(root,5,k=>{
      const b=+val(root,"rho")/10, result=val(root,"result"), pct=+val(root,"quantile")
      const paths=candidates(k,b,result)
      set(root,"rhoValue",show(b,1)+"/day")
      set(root,"quantileValue",pct+"%")
      let running=0
      const choice=paths.findIndex(row=>(running+=row.prob)>=pct/100)
      const chosen=paths[choice]
      const w=wChart(root), x=t=>54+(w*.57-54)*t/4, left=x(4)+12
      let img=text(x(0),19,"0","middle")+text(x(4),19,"Day 4","middle")+
        text(w-4,19,"Chance","end")
      if(w>=380) for(const t of times.slice(1,-1))img+=text(x(t),19,t,"middle")
      for(const [i,r] of paths.entries()){
        const y=48+32*i
        if(k===4&&i===choice) img+=rect(0,y-15,w,30,"warm",'rx="4"')
        img+=text(0,y+5,r.label)
        r.states.forEach((s,j)=>{
          img+=line(x(times[j]),y,x(times[j+1]),y,s?"blue":"axis",s?6:2,s?"":'stroke-dasharray="4 2"')
          if(j>0&&s!==r.states[j-1]) img+=dot(x(times[j]),y,4,"rust")
        })
        img+=rect(left,y-7,(w-left-64)*r.prob,14,"teal",'rx="2"')
        img+=text(w-4,y+5,frac(r.prob),"end")
      }
      for(const t of times.slice(1,-1))img+=line(x(t),26,x(t),286,"axis",1,'stroke-dasharray="2 4"')
      set(root,"plot",svg(w,293,"States after opportunities at 0.5, 1.2 and 3 days. "+
         paths.map(r=>r.label+" "+frac(r.prob)).join(", "),img))
      const screens=[
        ["Three possible dates","Every line starts susceptible. The letters give A’s states after days 0.5, 1.2 and 3. Each opportunity has a 40% chance of a change before considering B and the test."],
        ["B stayed susceptible until day 4","Longer infectious paths for A mean more time at risk for B. Weight each row by exp(−"+show(b,1)+" × days A was infectious). B’s background risk is common to every row."],
        ["B acquired on day 4","Multiply each row by "+show(.5+b,1)+" if A was infectious at the time, or by 0.5 if A was susceptible. Rescale so that the row probabilities add to one."],
        ["Use A’s test",result==="none"?"The missed visit is ignorable. The probabilities stay the same.":result==="neg"?"A negative result is 90% likely if A is susceptible and 20% likely if infectious.":"A positive result is 80% likely if A is infectious and 10% likely if susceptible."],
        ["Keep the real changes","Read down the rows until the cumulative chance reaches "+pct+"%. Path <strong>"+chosen.label+"</strong> has "+chosen.jumps+" state change"+(chosen.jumps===1?"":"s")+". Discard unused dates. The next update adds new random opportunities."]
      ]
      stage(root,k,5,...screens[k])
      set(root,"values",stats([["Any infection",frac(1-paths[0].prob),"On this set of dates"],
        ["Infectious at end",frac(paths.reduce((t,r)=>t+r.states[3]*r.prob,0)),"On these dates","teal"],
        ["Selected path",k===4?chosen.label:missing,"From last step","rust"]]))
      set(root,"table",table("Factors, before normalizing",["Path","Days I","Path weight","Waiting","B's event","Test","Probability now"],
        paths.map(r=>[r.label,show(r.days,1),show(r.prior,3),k>=1?show(r.survival,3):missing,k>=2?show(r.jump):missing,k>=3?show(r.test):missing,frac(r.prob,3)]),k===4?choice:-1))
    },5500)
    root.addEventListener("input",reset.refresh)
  }
  function planner(root) {
    const keys={
      ever:"EverInfected(4)",
      source:"InfectedBy(3, 2)",
      order:"Before(2, 3)",
      outside:"ParameterValue(:outside)"
    }
    const plans=figures.plans
    root.innerHTML = title("From question to plan","What work does this question need?") +
      '<div class="pg-form">'+
      select("Your question","question",[
        ["ever","Did D acquire infection?"],["order","Did B acquire before C?"],
        ["source","Did B infect C?"],["outside","How much outside risk?"]])+
      select("How to describe transmission","family",[
        ["total","Total hazard only"],["marginal","Rates by source, sum over links",true],
        ["network","Keep each source"],["phylo","Use dated sequences"]])+
      select("Study records","records",[
        ["visits","Three negative tests"],["none","No tests"],
        ["pin","Tests and B’s first date"],["complete","All histories known"]])+
      '</div><div aria-live="polite" data-part="decision"></div>'+
      `<details data-part="explanation"><summary>Inspect the Julia plan and run the example</summary>
        <p>Run from the repository root in the documentation project. <code>recommend</code> uses the model, records and question to choose a schedule. The schedule lists complete updates in order.</p>
        <pre class="pg-print" data-part="code"></pre>
        <p>Printed plan</p><pre class="pg-print" data-part="printed"></pre>
        <p>To choose the full sequence of updates yourself, pass <code>schedule=Schedule(moves...)</code> to <code>recommend</code>, where <code>moves</code> is your list of updates.</p>
        <p>Use the plan to run four chains and estimate the answer. Check agreement across chains before reporting it.</p>
        <pre class="pg-print" data-part="run"></pre></details>`
    function draw(){
      const f=val(root,"family"), e=val(root,"records"), q=val(root,"question")
      const id=f+"-"+e+"-"+q, p=plans[id]
      const illness=f==="phylo"
      const isFixed=e==="complete"
      const name=illness?"PhyloILM":f==="network"?"TNILM":"ILM"
      el(root,"explanation").hidden=!p
      if(!p){
        set(root,"decision",'<div class="pg-stage"><strong>No source probabilities from this interface.</strong> An acquisition rate tells us how often someone becomes infected. To attribute it to B, choose rates by source. Then check how often C had the episode in question.</div>')
        for (const field of ["code","run","printed"]) el(root,field).textContent=""
        return
      }
      const family={
        total:"The model supplies a single acquisition rate. The histories can still influence each other.",
        marginal:"The model gives a rate for each possible source. The target sums over source choices when scoring a history.",
        network:"Each draw retains a source for every acquisition, including an outside origin when appropriate.",
        phylo:"Four samples add evidence about ancestry. Date and source changes must account for their genetic likelihood."
      }[f]
      const estimator=p.estimator==="conditional" ?
        q==="source" ? "Average the chance B caused C’s first acquisition in draws where C acquired."+ (illness?" Each calculation holds the other links fixed.":"") + " This uses the histories as weighted by the fit." :
        "Average over D’s compatible paths conditional on the other people and rates." :
        q==="ever" ? (isFixed?"Read whether D acquired infection directly from the supplied history.":"Count draws in which D acquired at least once.") :
        q==="order" ? "Compare first acquisitions in draws where both B and C acquired." :
        q==="source" ? "Count draws with B as C’s first source among draws where C acquired." :
        "Read the outside rate in each draw."
      const path={
        conditional:"Change one person’s path using evidence, allowing the number of infections to change.",
        forward:"Propose a path using incoming risk. The acceptance step still accounts for effects on others.",
        paired:"Try dates together and also change their order. The schedule can replace a whole path too.",
        linked:"Try shifting related episodes, changing their order and reversing a link. Keep whole-path updates." +
          (f==="marginal"?" Temporary links help choose joint changes, then disappear.":""),
        fixed:"Supply the recorded paths when starting the fit. They stay fixed. Only unknown parameters and any retained links need sampling."
      }[p.strategy]
      const checks=isFixed ? {
        ever:"D has no recorded acquisition. Because the supplied history is complete, D’s status is fixed.",
        order:"B acquired on day 2 and C on day 3.25. The order is fixed by the supplied dates.",
        outside:"The dates are fixed but the outside rate is uncertain. Plot it by chain, compare it with its prior and check how it varies with the rate from infectious contacts.",
        source:"C acquired on day 3.25, when A and B were both infectious. Neither the source nor the rates are fixed. Compare support for B, A and outside infection across chains."+
          (illness?" Also check whether the other links change.":"")
      }[q] : q==="outside" ?
         "Check how the outside rate varies with the number of hidden cases. Compare its distribution with the prior." :
         q==="ever" ?
         "Compare episode counts and final status too. A person can recover before testing." :
         q==="source" ?
         "Report how often C acquired infection. When C acquired, check support for B across chains and compare with other possible sources." :
         "Measure how often both cases occur, how often their order changes and whether all chains agree."
      const when=e==="pin"?" B’s first acquisition stays on day 2.":e==="none"&&!illness?" Without observations or known histories this is a prior exercise.":""
      const update=p.steps.includes("RateGibbs") ?
        "Independent Gamma priors and a formula for each contribution allow a direct draw of the two competing rates."+
        (illness?" This draw conditions on the current parents. A separate step updates them using the sequences.":"") :
        "The schedule uses a general parameter update for the two rates."+
        (f==="total"?" The update calls your total-risk function at each proposed set of parameters.":"")
      set(root,"decision",`<div class="pg-stage"><strong>${name} · ${p.strategy} schedule</strong><br>${family}${when}</div>
        <ol class="pg-choice"><li><strong>Explore histories.</strong> ${path}</li>
        <li><strong>Learn rates.</strong> ${update}</li>
        <li><strong>Answer the question.</strong> ${estimator}</li></ol>
        <p class="pg-small"><strong>Check the draws.</strong> ${checks}</p>`)
      el(root,"code").textContent=`using Pathogen
include("docs/examples/plans/questions.jl")
fit = Plans.fit(:${f}, :${e})
question = ${keys[q]}${q==="source"?"  # recipient, source":""}
plan = recommend(fit, question)
display(plan)
display(plan.schedule)
display(plan.assessment.outbreak.observed)`
      el(root,"printed").textContent=p.printed
      el(root,"run").textContent=`using StableRNGs
result = infer(StableRNG(212), fit, plan; chains=4${isFixed?", history=Plans.recorded()":""})
display(posterior_estimates(result))`
    }
    root.addEventListener("change",draw)
    draw()
  }
  function duration(root) {
    root.innerHTML = title("Observation design","Will a visit catch the infection?")+
      '<div class="pg-form">'+slider("Mean infectious period","length",1,21,4)+
      slider("Test sensitivity","accuracy",0,100,94)+
      slider("Attendance","attend",0,100,90)+'</div>'+
      wrap("plot","pg-figure")+
      legend([["┄","purple","Still infectious at next scheduled visit"],["━","blue","One or more true positives"]])+
      scrub(root,1,28,3,"Interval between visits, in days")+
      wrap("values","pg-stats")+
      '<div data-part="explain" aria-live="polite" class="pg-stage"></div>'+
      '<div class="pg-actions">'+button("shorter","Try a two-day mean")+button("reset","Reset to four days")+'</div>'+
      details("table","Compare visit schedules")
    function draw(){
      const days=+val(root,"length"), sensitivity=+val(root,"accuracy")/100
      const attendance=+val(root,"attend")/100, gap=+val(root,"cursor"), q=attendance*sensitivity
      const survival=d=>-Math.expm1(-d/days)*days/d
      const detect=d=>survival(d)*q/(1-(1-q)*Math.exp(-d/days))
      const first=d=>survival(d)*q
      const intervals=range(1,28), marks=[1,3,7,9,14,21,28]
      const w=wChart(root), x=d=>51+(w-72)*(d-1)/27, y=v=>175-v*158
      let art=""
      for(const f of [0,.25,.5,.75,1]){
        art+=line(x(1),y(f),x(28),y(f))+text(x(1)-7,y(f)+5,frac(f,0),"end")
      }
      for(const d of (w<360 ? [1,7,14,21,28]:marks)) art+=text(x(d),195,d,"middle")
      art+=text(w/2,220,"Days between visits","middle")+
        line(x(gap),y(1),x(gap),y(0),"axis",1.6)+
        curve(intervals.map(d=>[x(d),y(survival(d))]),"purple",3,'stroke-dasharray="7 4"')+
        curve(intervals.map(d=>[x(d),y(detect(d))]),"blue",3)+
        rect(x(gap)-6,y(survival(gap))-6,12,12,"purple")+
        dot(x(gap),y(detect(gap)),5,"blue",'stroke="var(--panel)" stroke-width="1"')
      set(root,"plot",svg(w,229,`With ${gap} ${gap===1?"day":"days"} between visits, ${frac(survival(gap))} of episodes reach a scheduled visit and ${frac(detect(gap))} are detected. ${q?"Both chances fall as visits spread out.":"Detection remains at zero."}`,art))
      set(root,"readout",gap+(gap===1?" day":" days"))
      set(root,"lengthValue",days+(days===1?" day":" days"))
      set(root,"accuracyValue",frac(sensitivity,0))
      set(root,"attendValue",frac(attendance,0))
      set(root,"values",stats([
        ["Still infectious at next visit",frac(survival(gap)),`${frac(first(gap))} of all episodes detected then`,"purple"],
        ["Ever detected",frac(detect(gap)),"During this infectious spell","blue"],
        ["No detection",frac(1-detect(gap)),"Includes short spells","rust"]
      ]))
      set(root,"explain",`For every 100 episodes in people on the schedule, about <strong>${Math.round(100*(1-survival(gap)))}</strong> would end before the very next visit. ${q===1?"Every episode reaching a visit would be detected under perfect attendance and testing.":q===0?"No episode can produce a true positive under these settings.":"Missed tests or false negatives can also hide a longer episode."}`)
      const rows=[...new Set([...marks,gap])].sort((a,b)=>a-b)
      set(root,"table",table("Among all episodes in people scheduled for testing",["Days apart","Reach first visit","Detected then","Ever detected"],
        rows.map(d=>[d,frac(survival(d)),frac(first(d)),frac(detect(d))]),rows.indexOf(gap)))
    }
    animateCursor(root,draw,530)
    el(root,"shorter").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      el(root,"length").value=2
      draw()
    }
    el(root,"reset").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      for(const [key,v] of Object.entries({length:4,accuracy:94,attend:90,cursor:3})) el(root,key).value=v
      draw()
    }
  }
  function household(root){
    root.innerHTML=title("Household study · Dutch CoKids","How many other people became infected?")+
      '<div class="pg-form">'+select("Study-classified primary case","primary",[["child","Child"],["adult","Adult"]])+
      '</div>'+wrap("plot","pg-figure")+
      legend([["●","blue","Observed with 95% confidence interval"],["▧","rust","Model probability"]])+
      scrub(root,1,50,50,"Number of infectious stages")+
      wrap("values","pg-stats")+
      '<div data-part="explain" class="pg-stage" aria-live="polite"></div>'+
      details("table","Read all the household sizes and probabilities")
    function draw(){
      const group=val(root,"primary"), k=+val(root,"cursor")
      const {counts,intervals,frequencies}=figures.households[group]
      const n=counts.reduce((a,b)=>a+b,0), model=frequencies[k-1]
      const w=wChart(root), x=s=>52+(w-64)*(s+.5)/4, y=p=>199-182*p
      const rows=[]
      let art=""
      for(const f of [0,.25,.5,.75,1]){
        art+=line(50,y(f),w-9,y(f))+text(43,y(f)+5,frac(f,0),"end")
      }
      counts.forEach((c,i)=>{
        const mid=x(i), a=mid-10, b=mid+9, p=c/n
        const [lo,hi]=intervals[i]
        art+=rect(b-7,y(model[i]),14,y(0)-y(model[i]),"rust")+
          line(a,y(lo),a,y(hi),"blue",2.2)+
          line(a-5,y(lo),a+5,y(lo),"blue",2)+line(a-5,y(hi),a+5,y(hi),"blue",2)+
          dot(a,y(p),5,"blue")+text(mid,222,i,"middle")
        rows.push([i,c+" of "+n,frac(p),frac(lo)+" to "+frac(hi),frac(model[i])])
      })
      art+=text(w/2,248,"Additional cases","middle")
      set(root,"plot",svg(w,258,`In ${n} households with one ${group} primary case, counts for zero through three other cases were ${counts.join(", ")}. The model probabilities are ${model.map(p=>frac(p)).join(", ")}.`,art))
      set(root,"readout",k+" stage"+(k===1?"":"s"))
      set(root,"values",stats([
        ["None observed",counts[0]+" of "+n,"No additional cases","blue"],
        ["Model chance",frac(model[0]),"No additional cases","rust"],
        ["Duration SD",show(1/Math.sqrt(k)),"Mean duration = 1","teal"]
      ]))
      set(root,"explain",`Each infectious period lasts one time unit on average. Its standard deviation (SD) measures the variation in that duration. ${k===1?"One stage gives a broad range of durations, including many short periods.":"More stages make the durations more alike."} The household counts and the pair rates stay fixed.`)
      set(root,"table",table("One primary case, two children and two adults per household",
         ["Additional cases","Households","Observed","95% interval","Model"],rows))
    }
    animateCursor(root,draw,210)
  }

  function ancestry(root) {
    root.innerHTML=title("Two possible sources","Did A infect B, or did G infect both?")+
      '<div class="pg-form">'+slider("Differences in 10,000 sites","k",0,12,0)+
      slider("A’s share of risk at B’s infection","share",5,95,50)+
      select("Clock parameter λ per day","clock",[[0.00002,"0.00002"],[0.0001,"0.00010",true],[0.0002,"0.00020"]])+
      '</div>'+wrap("plot","pg-figure")+
      legend([["◆","rust","Transmission to B"],["●","blue","Collected sample"],["┃","teal","Lineages separate"]])+
      scrub(root,70,95,80,"When B acquires infection, in tenths of a day")+
      wrap("numbers","pg-stats")+'<div data-part="explain" aria-live="polite" class="pg-stage"></div>'+
      '<div class="pg-actions">'+button("reset","Restore the two matching samples")+'</div>'+
      details("table","Compare branch times and evidence")
    function draw(){
      const t=+val(root,"cursor")/10, k=+val(root,"k"), q=+val(root,"share")/100, rate=+val(root,"clock")
      // Trace back to the earlier of A's sample and B's acquisition on
      // the direct tree. On the other tree G transmitted to A on day 6.5.
      const direct=Math.min(t,9), D=19-2*direct, C=19-2*6.5
      const score=d=>{
        const change=-Math.expm1(-rate*d)/4
        return (10000-k)*Math.log1p(-3*change)+k*Math.log(change)
      }
      const logratio=score(D)-score(C)
      const p=q/(q+(1-q)*Math.exp(-logratio))
      set(root,"shareValue",frac(q,0))
      set(root,"kValue",String(k))
      set(root,"readout","B infected on day "+show(t,1))
      el(root,"cursor").setAttribute("aria-valuetext","Day "+show(t,1))
      const w=wChart(root), x=d=>36+(w-65)*(d-6)/4, top=53, bottom=176
      let art=""
      for(const d of range(6,10)){
        art+=line(x(d),top-15,x(d),bottom+53,"rule",1,'stroke-dasharray="3 5"')
        art+=text(x(d),251,String(d),"middle")
      }
      art+=text(5,251,"Day")
      for(const [y,link,split,prob] of [[top,true,direct,p],[bottom,false,6.5,1-p]]){
        const a=x(split), base=y+19
        art+=text(5,y-31,link?"1   G → A → B":"2   G → A and G → B")
        art+=text(w-6,y-31,frac(prob),"end")
        art+=text(6,y+4,"A")+text(6,y+42,"B")
        art+=line(x(6),base,a,base,"axis",2)
        art+=line(a,y,a,y+38,"teal",3)
        art+=line(a,y,x(9),y,"blue",3)
        art+=line(a,y+38,x(10),y+38,"blue",3)
        art+=dot(x(9),y,5,"blue")+dot(x(10),y+38,5,"blue")
        art+=`<path d="M ${x(t)} ${y+31} l 7 7 -7 7 -7 -7 Z" stroke="var(--panel)" fill="var(--rust)" stroke-width="1.3" />`
      }
      set(root,"plot",svg(w,265,`Two dated trees, with A sampled on day 9 and B on day 10. For direct transmission the lineages separate on day ${show(direct,1)}. For a shared source they separate on day 6.5.`,art))
      set(root,"numbers",stats([
        ["A before sequences",frac(q),"given the two possible sources"],
        ["A with sequences",frac(p),"given both collection dates","teal"],
        ["G with sequences",frac(1-p),"another transmission from G","rust"]
      ]))
      const favours=Math.abs(logratio)<0.001?"give almost equal weight to the two trees":logratio>0?"favour a shorter path between samples":"favour a longer path between samples"
      const after=t>=9?
        "A was sampled at or before transmission. Moving transmission later no longer changes the distance between these samples.":
        "Try moving B’s infection past A’s sample on day 9. Watch when the distance between the samples stops changing."
      set(root,"explain",`The sequences ${favours}. The direct path spans ${show(D,1)} branch-days. The path through G spans six. ${after}`)
      set(root,"table",table("Two trees for the same infection dates",["Source of B","Split day","Sum of times on branches","Relative sequence likelihood"],
        [["A",show(direct,1),show(D,1),Math.exp(Math.min(0,logratio)).toPrecision(3)],
         ["G","6.5","6.0",Math.exp(Math.min(0,-logratio)).toPrecision(3)]]))
    }
    animateCursor(root,draw,400)
    el(root,"reset").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      for(const [key,v] of Object.entries({clock:0.0001,k:0,share:50,cursor:80})) el(root,key).value=v
      draw()
    }
  }

  function sources(root){
    root.innerHTML=title("The moment of acquisition","How likely is a source at home?")+
      '<div class="pg-form">'+select("Roster size","size",[[24,"24 people"],[96,"96 people"],[500,"500 people"]])+
      slider("Contacts reserved for home","home",0,100,70)+
      slider("Infectious housemates","local",0,3,1)+
      select("Mean attempts while infectious","attempts",[[0.85,"0.85"],[2.4,"2.40",true],[5,"5.00"]])+
      select("Introduction rate per day","intro",[[0.008,"0.008"],[0.04,"0.04"]])+'</div>'+
      wrap("plot","pg-figure")+
      legend([["●","blue","Same home"],["■","purple","Other homes"],["◆","rust","Outside roster"]])+
      scrub(root,0,20,2,"Number infectious in other homes")+
      wrap("values","pg-stats")+'<div data-part="explain" aria-live="polite" class="pg-stage"></div>'+
      '<div class="pg-actions">'+button("reset","Restore 24 people")+'</div>'+
      details("table","Read the source shares for selected counts")
    const cursor=el(root,"cursor")
    function draw(){
      const n=+val(root,"size"), outside=n-4, local=+val(root,"local"), home=+val(root,"home")/100
      if(+cursor.max!==outside){
        const fraction=+cursor.value/+cursor.max
        cursor.max=outside
        cursor.value=Math.round(fraction*outside)
      }
      const k=+cursor.value, beta=+val(root,"attempts")/4, eps=+val(root,"intro")
      const away=(1-home)/(n-1), here=home/3+away
      const split=i=>{
        const household=local*here*beta, other=i*away*beta
        const h=eps+household+other
        return [household/h,other/h,eps/h]
      }
      const p=split(k), known=k+local
      const first=w=>beta*w/(.25+beta*w), direct=3*first(here)+outside*first(away)
      const w=wChart(root), x=i=>49+(w-69)*i/outside, y=v=>173-154*v
      const ticks=range(0,4).map(i=>i*outside/4)
      let plot=""
      for(const f of [0,.25,.5,.75,1]){
        plot+=line(x(0),y(f),x(outside),y(f))+text(41,y(f)+4,frac(f,0),"end")
      }
      for(const d of ticks) plot+=text(x(d),193,d,"middle")
      plot+=text(w/2,218,"Infectious in other homes","middle")+line(x(k),y(0),x(k),y(1),"axis",1.5)
      for(const [j,c,lineType] of [[0,"blue",""],[1,"purple",'stroke-dasharray="7 4"'],[2,"rust",'stroke-dasharray="2 4"']]){
        plot+=curve(range(0,outside).map(i=>[x(i),y(split(i)[j])]),c,2.7,lineType)
      }
      plot+=dot(x(k),y(p[0]),5.5,"blue")+
        rect(x(k)-5,y(p[1])-5,10,10,"purple")+
        `<path d="M ${x(k)} ${y(p[2])-6} l 6 6 -6 6 -6 -6 Z" fill="var(--rust)"/>`
      set(root,"plot",svg(w,227,`${local} infectious at home and ${k} infectious in other homes. The chance of a source at home is ${frac(p[0])}, in other homes ${frac(p[1])}, and outside the roster ${frac(p[2])}.`,plot))
      set(root,"readout",k+" of "+outside+" in other homes")
      set(root,"localValue",local+" of 3")
      set(root,"homeValue",frac(home,0))
      set(root,"values",stats([
        ["Same home",frac(p[0]),"All infectious housemates","blue"],
        ["Other homes",frac(p[1]),"All other roster members","purple"],
        ["Introduction",frac(p[2]),"From outside this roster","rust"]
      ]))
      const message=known===0?"Only the outside source can explain this acquisition.":home===1?
        "Only housemates and the external source can reach this person.":k>1?
        `The chance for <strong>one particular infectious person</strong> in another home is ${frac(p[1]/k,2)}. A large group share can coexist with weak support for each individual.`:
        "Increase the number infectious in other homes and see how much support remains for a household source."
      set(root,"explain",`<strong>${known} of ${n} people</strong> are infectious just before acquisition (${frac(known/n)}). ${message}
        <br>At the start of a separate outbreak with everyone else susceptible, a lone source would reach an average of <strong>${show(direct)} distinct recipients</strong> before recovery, ignoring other routes.`)
      const rows=[...new Set([...ticks,k])].sort((a,b)=>a-b)
      set(root,"table",table("Given an infection now",["Infectious in other homes","Same home","Other homes","Introduction"],
        rows.map(i=>[i,...split(i).map(v=>frac(v,2))]),rows.indexOf(k)))
    }
    const pause=player(root,()=>{
      const m=+cursor.max, jump=Math.max(1,Math.round(m/25))
      cursor.value=+cursor.value===m?0:Math.min(m,+cursor.value+jump)
      draw()
      return +cursor.value<m
    },510)
    root.addEventListener("input",draw)
    watch(root,draw)
    el(root,"reset").onclick=()=>{
      pause()
      for(const [key,v] of Object.entries({size:24,home:70,local:1,attempts:2.4,intro:0.008})) el(root,key).value=v
      cursor.max=20; cursor.value=2
      draw()
    }
    draw()
  }

  function notifications(root) {
    const data=figures.notifications
    const byRule=data.curves
    const rules=[
      ["separate","Separate imports","blue","Earlier imports add pressure"],
      ["combined","Count all as local","rust","Imports also count as local cases"],
      ["excluded","Exclude imports","teal","Only local cases add pressure"]
    ]
    const date=d=>Number(d.slice(-2))+(d.slice(5,7)==="03"?" Mar":" Apr")
    const last=data.dates.length-1
    const start=data.dates.indexOf(byRule.separate[0].date)
    const yMax=Math.ceil(Math.max(...Object.values(byRule).flat().map(r=>r.upper)))
    const nMax=Math.max(...data.cases.map((n,i)=>n+data.imports[i]))
    root.innerHTML=title("New South Wales · 2020","Same week, different assumptions")+
      `<div class="pg-small">These are notification dates. The lags are invented for this exercise. Interpret the differences between the curves with care.</div>`+
      wrap("plot","pg-figure")+
      legend([["■","muted","Local"],["▰","rust","Imported"],["━","blue","Separate"],["┅","rust","All local"],["···","teal","Exclude"]])+
      scrub(root,start,last,start+1,"Last day of the seven-day window")+
      wrap("values","pg-stats")+wrap("note","pg-stage")+
      details("table","Inspect counts, pressure and intervals")+
      `<div class="pg-small pg-line">Daily totals derived from <a href="https://data.nsw.gov.au/data/dataset/nsw-covid-19-cases-by-likely-source-of-infection">Data.NSW</a> under <a href="https://opendefinition.org/licenses/cc-by/">CC BY</a>. © State of New South Wales NSW Ministry of Health. For current information go to <a href="https://www.health.nsw.gov.au/">www.health.nsw.gov.au</a>.</div>`
    function draw() {
      const k=+val(root,"cursor"), i=k-start, days=data.dates
      const total=byRule.combined[i].cases, cases=byRule.separate[i].cases
      const end=date(days[k]), week=date(days[k-6])+" – "+end
      set(root,"readout",end)
      el(root,"cursor").setAttribute("aria-valuetext",week+" 2020")
      const W=wChart(root), dx=(W-51)/days.length, X=d=>35+dx*(d+.5)
      const Y=v=>316-137*v/yMax, left=X(-.5), right=X(last+.5)
      let ink=rect(X(k-6.5),31,dx*7,94,"wash")+
          text(5,18,"Notifications per day","start","label")+
          text(5,158,"R using notification dates","start","label")+
          text(left-6,39,nMax,"end","note")+text(left-6,127,0,"end","note")
      for(const [d,n] of data.cases.entries()){
        const scale=90/nMax, x=X(d)-dx*.41
        ink+=rect(x,124-n*scale,.82*dx,n*scale,"muted")+
             rect(x,124-(n+data.imports[d])*scale,.82*dx,data.imports[d]*scale,"rust")
      }
      ink+=line(left,124,right,124,"axis")
      for(let v=0;v<=yMax;v++) ink+=text(left-6,Y(v)+4,v,"end","note")+
          line(left,Y(v),right,Y(v),v===1?"axis":"rule",v===1?1.7:1)
      ink+=line(X(k),176,X(k),316,"axis",1.2)+line(X(k),30,X(k),124,"axis",1.2)
      for(const [index,[key,label,c]] of rules.entries()){
        const rows=byRule[key], r=rows[i]
        const style=["",'stroke-dasharray="8 3"','stroke-dasharray="1 4" stroke-linecap="round"'][index]
        ink+=curve(rows.map((row,j)=>[X(j+start),Y(row.rt)]),c,2.6,style)
        ink+=dot(X(k),Y(r.rt),4,c,'stroke="var(--panel)" stroke-width="1.4"')
      }
      for(const d of [0,start,30,last])ink+=text(X(d),338,date(days[d]),d===0?"start":d===last?"end":"middle","note")
      set(root,"plot",svg(W,347,"Local and imported notifications, then three estimates for seven days ending "+end,ink))
      set(root,"values",stats(rules.map(([key,label,c])=>{
        const v=byRule[key][i]
        return [label,show(v.rt),"95% interval "+show(v.lower)+" to "+show(v.upper),c]
      })))
      set(root,"note",`<strong>${week}</strong> · ${total} notifications, including ${cases} local and ${total-cases} imported. Calling imports local increases the count. Excluding imports reduces the pressure from earlier cases.`)
      set(root,"table",table("Seven days ending "+end+" 2020",["Rule","Counted as local","Pressure","Mean R","95% interval"],rules.map(([key,label])=>{
        const v=byRule[key][i]
        return [label,v.cases,show(v.pressure),show(v.rt),show(v.lower)+" to "+show(v.upper)]
      }))+table("Notifications in 2020",["Day","Local","Imported"],days.map((d,j)=>[date(d),data.cases[j],data.imports[j]]),k))
    }
    animateCursor(root,draw,580)
  }

  function contacts(root){
    const records=figures.contacts
    const e=records.find(v=>v.pair==="AE"), f=records.find(v=>v.pair==="AF")
    root.innerHTML=title("Measured proximity · Fictional infections","Which source looks more likely?")+
      '<div class="pg-small">Each point is a pair from one household. A spent more time with F, but met E more often.</div>'+
      wrap("plot","pg-figure")+
      legend([["●","blue","A and E"],["◆","rust","A and F"],["■","muted","Other pairs"]])+
      '<div class="pg-small pg-line">Weight on encounter count. The rest goes to duration.</div>'+
      scrub(root,0,100,0,"Percentage weight on encounter count")+
      '<div class="pg-actions">'+button("time","Duration only")+button("equal","Equal weights")+button("number","Count only")+'</div>'+
      wrap("values","pg-stats")+wrap("note","pg-stage")+
      details("table","Read all 15 pairs and their weights")
    const cursor=el(root,"cursor")
    for(const [key,v] of [["time",0],["equal",50],["number",100]]){
      el(root,key).onclick=()=>{
        cursor.value=v
        cursor.dispatchEvent(new Event("input",{bubbles:true}))
      }
    }
    function draw(){
      const q=(+cursor.value)/100
      const risk=r=>q*r.c+(1-q)*r.d
      const p=risk(e)/(risk(e)+risk(f))
      set(root,"readout",frac(q,0))
      cursor.setAttribute("aria-valuetext",frac(q,0)+" count, "+frac(1-q,0)+" duration")
      const w=wChart(root), X=t=>41+(w-60)*t/350, Y=m=>234-196*m/300
      let ink=text(5,17,"Total minutes","start","label")
      for(let level of [0,100,200,300]){
        ink+=line(X(0),Y(level),X(350),Y(level))+text(X(0)-8,Y(level)+4,level,"end","note")
        ink+=text(X(level),254,level,"middle","note")
      }
      ink+=text((w+22)/2,275,"Number of encounters","middle","note")
      for(const r of records){
        const x=X(r.count), y=Y(r.seconds/60)
        if(r===e)ink+=dot(x,y,5.5,"blue")+text(x+6,y+17,"A–E","start","label")
        else if(r===f)ink+=rect(x-5,y-5,10,10,"rust",'transform="rotate(45 '+x+' '+y+')"')+text(x-7,y-9,"A–F","end","label")
        else ink+=rect(x-2.5,y-2.5,5,5,"muted")
      }
      ink+=text(4,307,"Who was the source for A?","start","label")
      const span=w-15, start=7, divider=start+span*p
      ink+=rect(start,322,span*p,15,"blue")+rect(divider,322,span*(1-p),15,"rust")
      ink+=line(start+span/2,315,start+span/2,344,"ink",1.7)+line(divider,321,divider,338,"panel",2)
      ink+=text(start,360,"E   "+frac(p),"start","label")+text(w-8,360,frac(1-p)+"   F","end","label")
      set(root,"plot",svg(w,368,"Fifteen observed pairs, with A–E and A–F highlighted. Given that A acquired infection in this example, the chance E was the source is "+frac(p)+".",ink))
      set(root,"values",stats([
        ["A and E",show(risk(e))+" ×",e.count+" encounters, "+show(e.seconds/60,1)+" min"],
        ["A and F",show(risk(f))+" ×",f.count+" encounters, "+show(f.seconds/60,1)+" min","rust"]
      ]))
      const tie=Math.abs(p-.5)<.005
      const intro=tie?"The two sources are nearly tied.":(p>.5?"E":"F")+" has the greater weight."
      set(root,"note",intro+" A weight of 1 × means the pair has the average contact rate. Only E and F are infectious at this date, and we have assumed no outside source.")
      set(root,"table",table("Contacts over three study days",["Pair","Encounters","Seconds","Weight"],
        records.map(r=>[r.pair,r.count,r.seconds,show(risk(r),3)])))
    }
    animateCursor(root,draw,120)
  }
  function panels(root){
    // One letter per simulated outbreak, in seed order. The five groups
    // follow the five questions below. See the comparison at revision 770e6b4.
    const questions=["Person 7 acquired during follow-up","Outside rate","Contact rate",
                     "Infectious fraction at the end","New episodes during follow-up"]
    const runs={
      "slow": "bbbb bbbb bbbb bccc ccbc",
      "fast": "bbbb bbbb c--c cccc ----",
      "prevalent": "bbbb bbbb ---- c--- ----",
      "introductions": "bfbb bbbb c--- c-cc ----",
      "fewer": "bbbb bbbb ---- f-b- ----",
      "less_sensitive": "bbfb bbbb c--- ---- ----",
      "overstated": "bbbb bbbb cccc c-cc c---",
      "sparse": "bbbf bbbb ---- ---- ----",
      "household": "bccb bcbc ---c c--c ----",
      "omitted": "bbbb bbbb c--c cc-c c--c",
      "latent": "bbbf bcbb c-b- ccbc c---",
      "longer": "bcbb c-cc ---- cc-c ----",
      "larger": "f- cc -- -c --"
    }
    const conditions={
      slow:"0.85 attempts per case", fast:"2.4 attempts per case",
      prevalent:"Half infectious at entry", introductions:"More introductions",
      fewer:"9 days, 94% sensitive", less_sensitive:"3 days, 70% sensitive",
      overstated:"3 days, 70% fitted as 99%", sparse:"9 days, 70% sensitive",
      household:"Household effect included",omitted:"Household effect ignored",
      latent:"24 people, 18 days",longer:"24 people, 36 days",larger:"96 people, 18 days"
    }
    const groups=[
      ["Tests and visits",["fast","fewer","less_sensitive","overstated","sparse"],
        "The same simulated infections are viewed through different visit schedules and test sensitivities. The two fits with three-day gaps and 70% test sensitivity use identical test records. In one fit we wrongly assume 99% sensitivity. In each pair that fit ran for more conditional sweeps."],
      ["Spread and entry",["slow","fast","prevalent","introductions"],
        "The first two rows vary the average number of potentially infectious contacts per case. Contacts can repeat. In the last two rows we keep the average at 2.4, then change either the number already infectious from 2 to 12 out of 24 or the outside rate from 0.008 to 0.04 per day."],
      ["Household exposure",["household","omitted"],
        "In both fits we used the same tests. In the simulation, 70% of contacts were reserved for three housemates. The second fit gives all pairs the same weight."],
      ["Stages, size and duration",["latent","longer","larger"],
        "People pass through a latent period before they become infectious. Protection wanes after recovery. We lengthen observation or increase the roster. We allowed extra computing time for the two simulations with 96 people."],
      ["All 50 comparisons",Object.keys(runs),
        "The final three rows include a latent period and waning protection. Some other rows share the same outbreak and some use intentionally wrong assumptions. Treat the counts as a description of these runs."]
    ]
    const symbols={
      b:["B","teal","Both"],f:["F","blue","Forward only"],
      c:["C","purple","Conditional only"],"-":["×","rust","Neither"]
    }
    const badge=code=>{
      if(!code)return '<span role="img" aria-label="No run" title="No run">·</span>'
      const [letter,colour,label]=symbols[code]
      return '<span class="pg-outcome" role="img" aria-label="'+label+'" title="'+label+
             '" style="color:var(--'+colour+')">'+letter+'</span>'
    }
    root.innerHTML=title("Four chains per method","Which fits cleared the checks?")+
      '<div class="pg-form">'+select("What varies?","group",groups.map(([name],i)=>[i,name]))+
      select("What do you want to estimate?","question",questions.map((name,i)=>[i,name,i===2]))+'</div>'+
      wrap("scenario","pg-small")+legend(Object.values(symbols))+
      '<div class="pg-comparisons" data-part="rows"></div>'+
      '<div class="pg-stage" data-part="counts" role="status"></div>'+
      '<p class="pg-small">Each column is a simulation seed. A dot means no run. Run lengths varied. Counts exclude infections present at entry. Crosses mark comparisons where both schedules need further checks. Clearing a check cannot establish that the model fits the observations.</p>'
    function draw(){
      const group=+val(root,"group"),q=+val(root,"question")
      const [,cases,hint]=groups[group]
      const codes=cases.map(c=>runs[c].split(" ")[q])
      const pooled=codes.join("")
      const count=k=>Array.from(pooled).filter(x=>k.includes(x)).length
      const rows=cases.map((c,i)=>{
        const label=group===0&&c==="fast"?"3 days, 94% sensitive":conditions[c]
        return [label,...range(0,3).map(k=>badge(codes[i][k]))]
      })
      set(root,"scenario",hint)
      set(root,"rows",table(questions[q],["Setting","1","2","3","4"],rows))
      let s='<b>Forward</b> passed in '+count("bf")+' of '+pooled.length+' runs. '+
        '<b>Conditional</b> passed in '+count("bc")+' of '+pooled.length+'.'
      if(group===0&&q===2)s+=" The conditional sampler passed in one of four runs at the correct 70% sensitivity and in all four under the wrong assumption."
      if(group===3&&q===2)s+=" Neither schedule passed for the contact rate in either 96-person comparison."
      if(group===4&&q===4)s+=" Both cleared the check in just one comparison."
      set(root,"counts",s)
    }
    el(root,"group").onchange=draw
    el(root,"question").onchange=draw
    draw()
  }
  function ward(root){
    const groups=figures.wards
    root.innerHTML=title("Danish hospital records · 1853","Did early and late exits have similar outcomes?")+
      '<div class="pg-form">'+select("Records to compare","admitted",[
        ["all","All 251 completed stays"],["later","152 still in hospital after two days"]
      ])+'</div>'+
      wrap("description","pg-small")+wrap("plot","pg-figure")+
      legend([["●","rust","Observed deaths"],["┄","blue","Expected deaths"],["↕","blue","Central 95% at each time"]])+
      '<div class="pg-line pg-small">Count exits up to the end of the chosen stay length.</div>'+
      scrub(root,1,14,2,"Days since admission")+
      wrap("values","pg-stats")+wrap("note","pg-stage")+
      details("table","Read counts and ranges")
    const cursor=el(root,"cursor")
    el(root,"admitted").addEventListener("input",()=>{
      const late=val(root,"admitted")==="later"
      cursor.min=late ? 3 : 1
      cursor.value=late ? 5 : 2
    })
    function draw(){
      const rows=groups[val(root,"admitted")], day=+cursor.value
      const index=rows.findIndex(r=>r.stop===day), r=rows[index]
      const start=rows[0].stop-1
      const interval=start===0 ? "since admission" : "since the end of day 2"
      set(root,"readout","Day "+day)
      cursor.setAttribute("aria-valuetext",day+" days since admission")
      set(root,"description","If deaths were equally likely at every exit, where would the "+
        r.deaths+" death labels fall among these "+r.n+" exits?")
      const w=wChart(root), high=start ? 70 : 160, step=start ? 20 : 40
      const X=t=>38+(w-55)*(t-start)/(14-start), Y=y=>224-191*y/high
      let ink=text(3,18,"Deaths "+interval,"start","label")
      for(const y of range(0,high,step)){
        ink+=line(X(start),Y(y),X(14),Y(y))+text(X(start)-7,Y(y)+4,y,"end","note")
      }
      const by=w<360?4:2
      for(const t of range(start,14,by))ink+=text(X(t),244,t,"middle","note")
      if((14-start)%by)ink+=text(X(14),244,14,"middle","note")
      ink+=text((w+19)/2,268,"Days since admission","middle","note")
      ink+=line(X(day),Y(high),X(day),Y(0),"muted",1.3,'stroke-dasharray="2 3"')
      for(const p of rows){
        const x=X(p.stop), y=Y(p.upper), z=Y(p.lower), dx=p===r ? 5 : 3
        ink+=line(x,y,x,z,"blue",p===r ? 2.7 : 1.5)+line(x-dx,y,x+dx,y,"blue",1.5)+line(x-dx,z,x+dx,z,"blue",1.5)
      }
      const series=k=>[[X(start),Y(0)],...rows.map(p=>[X(p.stop),Y(p[k])])]
      ink+=curve(series("expected"),"blue",2,'stroke-dasharray="5 4"')
      ink+=curve(series("observed"),"rust",2.4)
      for(const p of rows)ink+=dot(X(p.stop),Y(p.observed),p===r ? 5.4 : 2.5,"rust")
      set(root,"plot",svg(w,278,"By day "+day+", "+r.observed+" deaths "+interval+
        " compared with "+show(r.expected,1)+" expected under equal odds.",ink))
      set(root,"values",stats([
        ["Observed deaths",r.observed,"among "+r.exits+" exits "+interval,"rust"],
        ["Expected deaths",show(r.expected,1),"central 95% from "+r.lower+" to "+r.upper]
      ]))
      const outside=r.observed>r.upper || r.observed<r.lower
      const where=outside ? (r.observed>r.upper ? "above" : "below") : "within"
      set(root,"note","The observed count lies "+where+" the range at day "+day+
        ". The range assumes the same chance of death at each exit in this group. "+
        (outside ? "Look at how risk may vary with length of stay." :
          "One total can hide a pattern earlier in the stay. Try moving the cutoff."))
      set(root,"table",table("Deaths among exits "+interval,["By day","Exits","Deaths","Expected","Central 95%"],
        rows.map(p=>[p.stop,p.exits,p.observed,show(p.expected,1),p.lower+"–"+p.upper]),index))
    }
    animateCursor(root,draw,1450)
  }

  function traces(root){
    root.innerHTML=title("Four chains · One known answer","Did the chains explore both orders?")+
      `<div class="pg-form">${select("Date and source updates","rule",[
          ["parts","One part at a time"],["both","Allow reversals"]
        ])}${select("Starting orders","start",[
          ["split","Two of each"],["a","All A first"],["b","All B first"]
        ])}</div>`+
      wrap("plot","pg-figure")+
      scrub(root,1,200,50,"Sweeps per chain")+
      `<div class="pg-actions">${button("again","New draws")}${button("original","Reset example")}</div>`+
      wrap("values","pg-stats")+wrap("reason","pg-stage")+
      details("records","Read the counts for each chain")
    let replicate=0
    function draw(){
      const n=+val(root,"cursor"), joint=val(root,"rule")==="both", start=val(root,"start")
      const q=joint ? .5 : .005
      set(root,"readout",n+(n===1?" sweep":" sweeps"))
      el(root,"cursor").setAttribute("aria-valuetext",n+" sweeps per chain")
      // Draw from the two-state order chain after averaging over the parent.
      // Reserve a stream of 200 uniforms for each row so scrubbing replays it.
      let seed=613017+104729*replicate
      const traces=range(1,4).map(c=>{
        const first=start==="a"||(start==="split"&&c%2===1)
        const states=[first]
        let flips=0, hits=0
        for(let i=1;i<=200;i++){
          seed=(48271*seed)%2147483647
          if(i>n)continue
          const change=seed/2147483647<q
          states.push(change ? !states[i-1] : states[i-1])
          if(change)flips++
          if(states[i])hits++
        }
        return {c,first,states,flips,hits}
      })
      const stable=traces.filter(t=>!t.flips).length
      const pool=traces.reduce((a,t)=>a+t.hits,0)/(4*n)
      const W=wChart(root), left=Math.max(0,n-50), X=i=>48+(W-120)*(i-left)/50
      let ink=text(2,16,"Chain","start","label")+text(W-3,16,"A first","end","label")+
        text(X(left+25),16,"Up A · Down B","middle","note")
      for(const i of range(left,left+50,10)){
        ink+=line(X(i),30,X(i),234,"rule",1.1)+text(X(i),252,i,"middle","note")
      }
      const rows=[]
      for(const t of traces){
        const yc=53+(t.c-1)*51, Y=a=>yc+(a?-13:13)
        const path=[[X(left),Y(t.states[left])]]
        for(let i=left+1;i<=n;i++){
          path.push([X(i),Y(t.states[i-1])])
          if(t.states[i]!==t.states[i-1])path.push([X(i),Y(t.states[i])])
        }
        ink+=text(9,yc+4,t.c,"start","label")+
          text(39,Y(true)+4,"A","end","note")+text(39,Y(false)+4,"B","end","note")+
          text(W-3,yc+4,frac(t.hits/n),"end","label")
        for(const h of [true,false]) ink+=line(X(left),Y(h),X(left+50),Y(h),"rule",1.2)
        ink+=curve(path,"blue",2)+dot(X(n),Y(t.states[n]),4,"ink")
        rows.push([t.c,t.first?"A":"B",t.flips,t.hits,n-t.hits])
      }
      ink+=text(X(left+25),274,"Sweep","middle","note")
      const alt=traces.map(t=>"Chain "+t.c+" starts with "+(t.first?"A":"B")+", changes order "+t.flips+" times and puts A first on "+t.hits+" of "+n+" draws.").join(" ")
      set(root,"plot",svg(W,282,alt,ink))
      const none=(1-q)**(4*n)
      set(root,"values",stats([
        ["A first",frac(pool),"Across "+(4*n)+" draws"],
        ["Never switched",stable+" of 4","Chains through sweep "+n,"rust"],
        ["Chance all four stay put",none<.001?"Below 0.1%":frac(none),frac(q)+" switch chance per step","teal"]
      ]))
      const message=stable===4?
        (start==="split"?"The average is exactly right because of the starting orders. Every chain stayed put.":"All four chains copied the same starting order. Agreement here is misleading."):
        (stable>0?"At least one chain stayed in its starting order. Check the chains separately before combining them.":
          "Each chain has tried both orders. Compare the fraction of draws with A first in each row. The longer the runs in one order, the less information each sweep adds.")
      set(root,"reason",message+" The lines show up to the last 50 sweeps. Percentages use all draws since the start and exclude sweep zero. Example "+(replicate+1)+".")
      set(root,"records",table("Counts across "+n+" sweeps per chain",["Chain","First at start","Switches","A first","B first"],rows))
    }
    function refresh(){
      root.dispatchEvent(new Event("pg-pause"))
      draw()
    }
    el(root,"again").onclick=()=>{replicate=(replicate+1)%1000; refresh()}
    el(root,"original").onclick=()=>{
      replicate=0
      el(root,"rule").value="parts"
      el(root,"start").value="split"
      el(root,"cursor").value=50
      refresh()
    }
    animateCursor(root,draw,94)
  }

  function voyages(root){
    const {passengers,crew,observed,total,before}=figures.voyages
    root.innerHTML=title("78 reports · Two groups","Whose reported proportion looks higher?")+
      '<div class="pg-form">'+select("Odds of reporting for passengers, relative to crew","odds",[
        [0,"Half as high"],[1,"Equal odds",true],[2,"1.5 times as high"],[3,"Twice as high"],[4,"Three times as high"]
      ])+'</div>'+
      wrap("subtitle","pg-small")+wrap("plot","pg-figure")+
      legend([["┃","blue","All allocations"],["▮","rust","After selection"],["┄","muted","72 observed"],["▧","muted","Excluded by the rule"]])+
      scrub(root,0,40,30,"Threshold for listing in either group")+
      '<div class="pg-actions">'+button("low","Set 2%")+button("high","Set 3%")+button("reset","Reset example")+'</div>'+
      wrap("values","pg-stats")+wrap("note","pg-stage")+
      details("table","See the possible counts and their probabilities")
    function draw(){
      const idx=+val(root,"odds"), w=before[idx], step=+val(root,"cursor")
      const threshold=(step/10).toFixed(1)+"%"
      const lo=Math.ceil(passengers*step/1000), hi=total-Math.ceil(crew*step/1000)
      const keep=i=>i>=lo||i<=hi
      const p=lo<=hi+1 ? 1 : w.reduce((a,v,i)=>a+(keep(i)?v:0),0)
      const post=w.map((x,i)=>keep(i)?x/p:0)
      const higher=v=>v.reduce((a,f,i)=>a+(i*crew>(total-i)*passengers?f:0),0)
      const pct=x=>x===0?"0%":x<.0001?"Below 0.01%":x===1?"100%":x>.9999?"Above 99.99%":frac(x,x<.01||x>.99?2:1)
      const fine=x=>x===0?"0%":x<1e-5?"Below 0.001%":x>.99999?"Above 99.999%":frac(x,3)
      set(root,"readout",threshold)
      el(root,"cursor").setAttribute("aria-valuetext",threshold)
      set(root,"subtitle","2,264 passengers and 943 crew. For each possible passenger count, the remaining reports belong to crew.")
      const W=wChart(root), span=(W-66)/(total+1)
      const X=i=>48+span*(i+.5)
      const peak=Math.ceil(20*Math.max(...w,...post))/20
      let ink=""
      for(const [k,data,color,label] of [[0,w,"blue","All allocations"],[1,post,"rust","After selection"]]){
        const floor=115+122*k, y=x=>floor-80*x/peak
        ink+=text(3,floor-96,label,"start","label")
        if(lo>hi+1){
          const first=X(hi+.5),last=X(Math.min(lo-.5,total+.5))
          ink+=rect(first,y(peak),last-first,80,"muted",'fill-opacity=".16"')+
            line(first,y(peak),first,floor,"muted",1)+line(last,y(peak),last,floor,"muted",1)
        }
        for(const value of [0,peak/2,peak]){
          ink+=line(X(-.5),y(value),X(total+.5),y(value),"rule")+
            text(42,y(value)+4,frac(value,Math.round(value*1000)%10 ? 1 : 0),"end","note")
        }
        for(let i=0;i<=total;i++){
          ink+=rect(X(i)-span*.42,y(data[i]),span*.84,floor-y(data[i]),color)
        }
        ink+=line(X(observed),y(peak)-6,X(observed),floor,"ink",1.6,'stroke-dasharray="4 3"')
      }
      for(let i of [0,15,30,45,60,78])ink+=text(X(i),257,i,"middle","note")
      ink+=text((X(0)+X(total))/2,279,"Passenger reports out of 78","middle","label")
      const text1=pct(higher(w)), text2=pct(higher(post))
      set(root,"plot",svg(W,288,"Probability of each passenger count before and after the "+threshold+" rule. The chance of a higher passenger proportion goes from "+text1+" to "+text2+".",ink))
      set(root,"values",stats([
        ["Passengers higher",text1,"Before selection"],
        ["Passengers higher",text2,"Among listed voyages","rust"],
        ["Meet the rule",pct(p),"Given 78 reports","teal"]
      ]))
      const limit=total-hi
      let msg="At "+threshold+", listing requires at least "+lo+" passenger reports or "+limit+" crew reports. "
      if(!keep(observed))msg+="The actual counts of 72 and 6 would fail this rule. An analysis of this record under that rule alone would be inconsistent."
      else if(lo<=hi+1)msg+="With 78 reports, every allocation qualifies. The two distributions match."
      else msg+="The rule removes all allocations with "+(lo===hi+2?(hi+1):(hi+1)+" to "+(Math.min(total,lo-1)))+" passenger reports. We rescale the remaining probabilities to sum to one."
      set(root,"note",msg)
      set(root,"table",table("Reports given the combined count",["Passengers","Crew","Meets rule","Before","After"],
        w.map((v,i)=>[i,total-i,keep(i)?"Yes":"No",fine(v),fine(post[i])]),observed))
    }
    function jump(n){
      el(root,"cursor").value=n
      el(root,"cursor").dispatchEvent(new Event("input",{bubbles:true}))
    }
    el(root,"low").onclick=()=>jump(20)
    el(root,"high").onclick=()=>jump(30)
    el(root,"reset").onclick=()=>{el(root,"odds").value=1; jump(30)}
    animateCursor(root,draw,250)
  }
  function temper(root){
    root.innerHTML=title("Two indistinguishable samples","Can a change of source reach the full fit?")+
      '<div class="pg-form">'+select("Possible origins of C and D","origins",[
        ["local","Two equally likely local sources, A and B"],
        ["outside","A or an outside source"]])+'</div>'+
      legend([["━","blue","Full sequence weight"],["┄","rust","Auxiliary chain"]])+
      wrap("plot","pg-figure")+
      '<div class="pg-legend">Reduce the weight given to the sequence match</div>'+
      scrub(root,0,100,0,"Reduction in sequence weight, in percent")+
      wrap("numbers","pg-stats")+
      '<div class="pg-stage" data-part="explain" aria-live="polite"></div>'+
      details("table","Check the four transmission probabilities")
    const factor=(1+3*Math.exp(-.02*3.5))**8
    function percent(p){
      return p>0&&p<.001?(p*100).toPrecision(2)+"%":p<1&&p>.999?">99.9%":frac(p,1)
    }
    function draw(){
      const local=val(root,"origins")==="local", beta=1-Number(val(root,"cursor"))/100
      const other=local?"B":"outside", boost=local?1:Math.sqrt(factor)
      const probabilities=t=>{
        const raw=[factor**t,boost,boost,local?factor**t:boost**2]
        const sum=raw.reduce((x,y)=>x+y,0)
        return raw.map(n=>n/sum)
      }
      const cold=probabilities(1), warm=probabilities(beta)
      const w=wChart(root), x=3, width=w-83
      const labels=["Both from A","One from each",local?"Both from B":"Both from outside"]
      let art=""
      labels.forEach((label,i)=>{
        const y=18+78*i
        art+=text(x,y,label,"start","label")
        ;[cold,warm].forEach((p,j)=>{
          const f=i===0?p[0]:i===1?p[1]+p[2]:p[3]
          const h=y+17+j*20
          art+=line(x,h,x+width,h,"rule",2)+
            line(x,h,x+width*f,h,j?"rust":"blue",7,j?'stroke-dasharray="7 3"':"")+
            text(w-3,h+4,percent(f),"end")
        })
      })
      const swap=local?1:factor**(beta-1)
      const split=boost/(factor**beta+boost)
      const rate=frac(beta,0)
      set(root,"plot",svg(w,231,"Full and auxiliary probabilities for three explanations. Exact values are in the table below.",art))
      set(root,"readout",rate)
      el(root,"cursor").setAttribute("aria-valuetext",rate+" sequence weight")
      set(root,"numbers",stats([["Sequence weight",rate,"Auxiliary chain"],
        ["Split the pair",percent(split),"Redraw one parent when both come from A","rust"],
        ["Accept a swap",percent(swap),"Both from A for both from "+other,"teal"]]))
      set(root,"explain",local?
        "A and B are equally plausible sources. Either can explain why C and D match. With less sequence weight a single link can change more easily. Swapping two shared sources always succeeds here.":
        "The outside pressure is much stronger than the pressure from A. Giving the match less weight favours two introductions. Sending that history straight to the full fit becomes harder when the full chain has both cases from A.")
      set(root,"table",table("Probabilities under the model at each weight",["Source for C","Source for D","Full","Auxiliary"],
        cold.map((v,k)=>[k<2?"A":other,k%2?other:"A",percent(v),percent(warm[k])])))
    }
    animateCursor(root,draw,70)
  }

  function spacing(root){
    root.innerHTML=title("Same contacts and sequences throughout a fit","Where can histories cross?")+
      '<div class="pg-form">'+select("Matching sites","sites",[["80","80 matching sites"],["40","40 matching sites"],["8","8 matching sites"]])+
      select("Number of chains in one group","levels",[["6","Six weights"],["4","Four weights"],["10","Ten weights"]])+'</div>'+
      legend([["■","rust","Least likely exchange"],["●","blue","Other exchanges"]])+
      wrap("plot","pg-figure")+wrap("numbers","pg-stats")+steps()+
      details("table","See the transmission and exchange probabilities")
    const format=x=>x>=.99995?">99.99%":x<.00005?"&lt;0.01%":frac(x,2)
    const reset=walk(root,3,step=>{
      const n=Number(val(root,"levels")), gain=Number(val(root,"sites"))*Math.log(1+3*Math.exp(-.07))
      // Outside pressure is 25 times the local contribution. The three
      // alternatives to A infecting both have combined weight 25² + 2 × 25.
      const shared=b=>1/(1+675*Math.exp(-gain*b))
      const distance=(a,b)=>Math.sqrt((a-b)*gain*(shared(a)-shared(b)))
      let b=Array.from({length:n},(_,i)=>(n-1-i)/(n-1))
      for(let k=0;k<step;k++){
        const costs=b.slice(1).map((x,i)=>distance(b[i],x))
        const total=costs.reduce((x,y)=>x+y,0)
        b=b.map((v,i)=>{
          if(i===0||i===n-1)return v
          let j=0, gap=total*i/(n-1)
          while(j<n-2&&costs[j]<gap)gap-=costs[j++]
          return b[j]+(b[j+1]-b[j])*gap/costs[j]
        })
      }
      // Split assignments and two introductions have equal likelihood.
      // On average a swap fails with probability p(high)-p(low).
      const chance=b.slice(1).map((x,i)=>1-shared(b[i])+shared(x))
      const slow=chance.indexOf(Math.min(...chance)), w=wChart(root)
      const wide=w>=560, start=wide?162:104, end=w-(wide?87:70), dy=n===10?32:42
      let art=text(2,14,wide?"Sequence weights":"Weights","start","label")+
        text(w-2,14,wide?"Expected share of accepted exchanges":"Swap chance","end","label")
      const pairs=chance.map((p,i)=>show(b[i],3)+" ↔ "+show(b[i+1],3))
      chance.forEach((p,i)=>{
        const y=42+i*dy, x=start+p*(end-start), color=i===slow?"rust":"blue"
        art+=text(2,y+4,pairs[i],"start",wide?"label":"note")+
          line(start,y,end,y,"rule",2)+line(start,y,x,y,color,5)+
          (i===slow?rect(x-5,y-5,10,10,color):dot(x,y,5,color))+
          text(w-2,y+4,p>=.99995?"over 99%":format(p),"end",wide?"label":"note")
      })
      const desc=chance.map((p,i)=>pairs[i]+" "+format(p)).join(". ")
      set(root,"plot",svg(w,59+(n-2)*dy,"Average exchange probabilities. "+desc,art))
      set(root,"numbers",stats([["Slowest exchange",format(chance[slow]),"Acceptance probability","rust"],
        ["No successes",format((1-chance[slow])**100),"In 100 independent tries at this gap","blue"],
        ["A infected both",format(shared(1)),"Full sequence evidence","teal"]]))
      const explain=[
        "All weights are equally spaced. Look for a short bar. The two chains on either side favour different sources even though they use the same contact data.",
        "Put more levels where the mean sequence scores differ most. Check every exchange again. The hardest one can move.",
        "Repeat with the new weights. The full probability that A infected both people stays the same. A chain can still get stuck on the dates."
      ]
      stage(root,step,3,["Equal steps","First adjustment","Second adjustment"][step],explain[step])
      set(root,"table",table("Each chain and the next lower weight",["Weight","A infected both","Distance","Accept exchange"],
        b.map((x,i)=>[show(x,4),format(shared(x)),i<n-1?show(distance(x,b[i+1]),3):"—",i<n-1?format(chance[i]):"—"]))+
        '<p class="pg-note">These are exact calculations at equilibrium. In a real run successive attempts can be correlated. The chance of no successes is a comparison for independent attempts.</p>')
    })
    for(const part of ["levels","sites"])el(root,part).onchange=reset
  }

  function summedParents(root,step,initial,names,truth,outside,pct){
    const w=wChart(root), left=34, width=w-left-74
    const colour=k=>k===0?"blue":k===3?"rust":"teal"
    // Freeze the uniforms so that changing only the exposure is meaningful.
    const offsets=step<=2 ? [.22,.92,.52,.64,.07,.98,.82,.35] :
                  step<=4 ? [.21,.94,.63,.19,.80,.12,.51,.74] :
                            [.68,.50,.77,.06,.54,.98,.35,.44]
    function choice(u){
      for(let k=0;k<3;k++){
        u-=truth[k]
        if(u<0)return k
      }
      return 3
    }
    const drawn=step ? offsets.map(choice) : initial.map(r=>r.k)
    const counts=names.map((_,i)=>drawn.filter(k=>i===k).length)
    let art=text(2,16,step?"All possible sources":"Initial proposals","start","label")
    names.forEach((label,k)=>{
      const y=42+33*k
      art+=text(2,y+4,label)+line(left,y,w-74,y,"rule",1.5)+
        rect(left,y-6,width*truth[k],12,colour(k))+text(w-1,y+4,pct(truth[k]),"end")
    })
    art+=line(0,163,w,163)+text(2,189,step?"One draw per particle":"Eight starting particles","start","label")
    drawn.forEach((v,j)=>{
      const x=w*(j+.5)/8
      art+=text(x,220,names[v],"middle")+line(x-w/22,232,x+w/22,232,colour(v),4)+text(x,258,j+1,"middle","label")
    })
    set(root,"key","Letters give the sources for C and D in order. "+
      (outside?"X means an outside introduction.":"AB means A infected C and B infected D.")+
      " Here every particle has the same dates and rates.")
    set(root,"plot",svg(w,274,"Assignment probabilities above, eight draws below. "+
      names.map((n,i)=>n+" "+pct(truth[i])+", drawn "+counts[i]+" times").join(". "),art))
    set(root,"numbers",stats([["Effective size","8.0","Eight equal weights"],
      ["Both from A",counts[0]+" of 8","In these draws","teal"],
      ["Both from A",pct(truth[0]),step?"Summing all four options":"Starting share","rust"]]))
    const parts=[
      ["Begin with the same eight histories","Each starts with one assignment. We can also ask what the other three assignments would imply for that particle."],
      ["Include all four assignments",outside?"Exposure gives nearly all the weight to XX. All eight draws below happen to be XX. The sum above still includes AA, even at this low probability.":"The field evidence gives the four possibilities equal weight. All four enter each particle’s calculation even if they appear in different numbers below."],
      ["Check the particle weights","Every particle has the same four options here. Their sums agree, so the particles keep equal weights. There is no need to make copies."],
      ["Add half the sequence evidence","Multiply the exposure weight of each option by the square root of its sequence likelihood. Sum over all four options. The bars show each option’s share of that sum."],
      ["Keep the complete histories","At each new weight we draw a pair of parents for each history. These draws can feed other updates. For the next sum, we still consider every possible pair."],
      ["Report the probability","With all the sequence evidence, the sample gives "+counts[0]+" out of eight. Averaging over all four options gives "+pct(truth[0])+". This is exact here because only the parents are unknown."]]
    stage(root,step,parts.length,...parts[step])
    set(root,"table",table("Four possible assignments and eight draws",["Sources","Probability","Draws"],
      names.map((k,i)=>[k,pct(truth[i]),counts[i]])))
  }

  // Enumerate the independent proposal slots, preserving repeats. The
  // distribution after a step includes retaining the current source.
  function parentPool(root){
    const names=["Outside","A","B","C"], p=[.4,.1,.2,.3], q=p.map(x=>x/2+1/8)
    const normalize=a=>{const sum=a.reduce((s,x)=>s+x,0); return a.map(x=>x/sum)}
    const counts=[0,1,2,4,8,16,32]
    root.innerHTML=title("Three infectious contacts and an outside source","How fast can the estimate change?")+
      '<div class="pg-form">'+select("Starting source","start",names.map((name,i)=>[i,name]))+
      select("New proposals per update","size",[[1,"One"],[2,"Two",true],[3,"Check every source"]])+
      select("Matching sites for A","sites",[0,1,2,4].map(i=>[i,i===0?"No sequences":String(i),i===2]))+'</div>'+
      legend([["▬","blue","Expected fraction across chains"],["│","rust","Full conditional probability"]])+
      wrap("plot","pg-figure")+wrap("numbers","pg-stats")+steps()+
      details("table","Read the probabilities and check a single update")
    const reset=walk(root,counts.length,step=>{
      const start=Number(val(root,"start")), k=Number(val(root,"size")), sites=Number(val(root,"sites"))
      const target=normalize(p.map((x,i)=>i===1 ? x*(1+3*Math.exp(-.02*3.5))**sites : x))
      const chance=k===3 ? 1 : 1-(1-q[1])**k
      const matrix=names.map((_,i)=>{
        if(k===3)return target
        const row=[0,0,0,0]
        function add(pool,probability){
          if(pool.length<=k){
            q.forEach((v,j)=>add([...pool,j],probability*v))
          }else{
            normalize(pool.map(j=>target[j]/q[j])).forEach((v,s)=>{row[pool[s]]+=probability*v})
          }
        }
        add([i],1)
        return row
      })
      let now=names.map((_,i)=>Number(i===start))
      for(let n=0;n<counts[step];n++){
        now=names.map((_,j)=>matrix.reduce((s,row,i)=>s+now[i]*row[j],0))
      }
      const w=wChart(root), x=66, span=w-x-59
      let art=""
      for(const t of [0,.5,1]){
        const a=x+span*t
        art+=text(a,15,frac(t,0),"middle","note")+line(a,23,a,176)
      }
      names.forEach((name,i)=>{
        const y=43+37*i, marker=x+target[i]*span
        art+=text(1,y+4,name,"start",i===1?"label":"")+
          rect(x,y-6,span*now[i],12,"blue")+
          line(marker,y-12,marker,y+12,"rust",3)+text(w-1,y+4,frac(now[i]),"end","label")
      })
      const n=counts[step], label=n===1?"After one update":n?"After "+n+" updates":"Before any updates"
      set(root,"plot",svg(w,184,label+". "+names.map((name,i)=>name+" "+frac(now[i])+
        ", target "+frac(target[i])).join(". "),art))
      set(root,"numbers",stats([["Consider A",frac(chance),k===3?"All sources checked":"In at least one new slot"],
        ["Choose A",frac(now[1]),label],["Target for A",frac(target[1]),"All evidence","rust"]]))
      const initial=start ? names[start] : "an outside source"
      const message=!n ? "Every chain starts with "+initial+". Press Play to see the distribution across chains. Dates and other links stay fixed." :
        k===3 ? "Checking every source gives the target distribution in one update. Further draws still vary from chain to chain." :
        step===1 ? "Keep "+initial+" in the comparison. "+(start===1 ?
          "A can stay even if it never appears among the new proposals." :
          "The chain can only reach A if one of the new proposals includes A.") :
        "The bars show the average over all possible draws. A single chain chooses just one parent at each step. Try a different starting source or check every parent."
      stage(root,step,counts.length,label,message)
      set(root,"table",table("Choosing a source",["Source","Before sequences","Target","Now"],
        names.map((v,i)=>[v,frac(p[i]),frac(target[i],2),frac(now[i],2)]))+
        table("Where can one update lead?",["Start",...names],
          matrix.map((row,i)=>[names[i],...row.map(x=>frac(x,2))]),start))
    },1950)
    root.addEventListener("change",reset)
  }

  function pairPool(root){
    const factor=(1+3*Math.exp(-.02*3.5))**8, s=1/Math.sqrt(factor)
    const levels=[0,.5,.8,.95,1]
    // Each entry is [source of C, source of D]. The two sets of
    // numbered contacts are disjoint. Only A can transmit to both.
    const lists={
      twice:[[3,8],[0,0],[13,5],[0,0],[15,15]],
      never:[[3,8],[7,2],[13,5],[0,11],[15,15]],
      four:[[3,8],[0,0],[0,0],[0,0],[0,0]]
    }
    const label=(k,child)=>!k?"A":k===15?"Out":child+k
    const rate=k=>(k?1/15:s)/(1+s)
    const mix=k=>(rate(k)+1/16)/2
    root.innerHTML=title("Two recipients · 16 possible sources each","Which pairs get a chance?")+
      '<div class="pg-form">'+select("Five slots in this comparison","pairs",
        [["twice","A infected both · two slots"],["never","A infected both · no slots"],["four","A infected both · four slots"]])+
      select("Weights","correction",[["yes","Account for the proposal"],["no","Skip correction (wrong)"]])+'</div>'+
      wrap("plot","pg-figure")+wrap("numbers","pg-stats")+steps()+
      details("table","Check the calculation for each slot")+
      (figures?.shared_source ? details("shared","What changes if A’s own infection is uncertain?") : "")
    const reset=walk(root,levels.length,step=>{
      const power=levels[step], correct=val(root,"correction")==="yes"
      const rows=lists[val(root,"pairs")].map(([i,j])=>{
        const same=i===0&&j===0, p=rate(i)*rate(j)
        const q=(mix(i)*mix(j)+Number(same))/2
        const match=same?factor**power:1
        const name=label(i,"C")+" / "+label(j,"D")
        return {i,j,name,same,p,q,match,weight:p*match/(correct?q:1)}
      })
      const total=rows.reduce((a,r)=>a+r.weight,0)
      const common=rows.filter(r=>r.same)
      const result=common.reduce((a,r)=>a+r.weight,0)/total
      const exact=s*s*factor**power/(1+2*s+s*s*factor**power)
      const fmt=x=>x>0&&x<.001?frac(x,4):frac(x)
      const w=wChart(root), side=w>=610, unit=12, size=16*unit
      const left=side?39:Math.round((w-size)/2+7), top=49
      const offset=side?left+size+43:0, base=side?0:262
      let art=text(left+size/2,14,"Source of D","middle","label")
      art+='<g transform="translate('+(left-23)+' '+(top+size/2)+') rotate(-90)">'+text(0,0,"Source of C","middle","label")+'</g>'
      for(let i=0;i<=16;i++){
        const x=left+i*unit, y=top+i*unit
        art+=line(x,top,x,top+size)+line(left,y,left+size,y)
        if(i===0||i===15){
          const key=i===0?"A":"O"
          art+=text(x+unit/2,top-6,key,"middle","note")+text(left-6,y+10,key,"end","note")
        }
      }
      art+=text(left+size/2,top-6,"14 other contacts","middle","note")
      art+=text(offset,base+15,"C / D","start","label")+text(w-1,base+15,"Share of weight","end","label")
      rows.forEach((r,i)=>{
        const y=base+47+41*i, color=r.same?"rust":"blue"
        const x=left+r.j*unit+6, v=top+r.i*unit+6
        art+=r.same?rect(x-5,v-5,10,10,color):dot(x,v,5,color)
        const a=offset+79, len=w-a-62
        art+=text(offset,y+4,r.name,"start",r.same?"label":"")+line(a,y,a+len,y,"rule",2)
        art+=rect(a,y-7,len*r.weight/total,14,color)+text(w-1,y+4,fmt(r.weight/total),"end","label")
      })
      const desc=rows.map(r=>r.name+" "+fmt(r.weight/total)).join(". ")
      set(root,"plot",svg(w,base+251,"A and outside are labelled A and O. Source of C, source of D and weight in each slot. "+desc,art))
      set(root,"numbers",stats([["Sequence weight",show(power,2),"Zero to full evidence"],
        [correct?"Choose A for both":"Incorrect result",fmt(result),"Given these five slots","rust"],
        ["Reference",fmt(exact),"All 256 pairs","green"]]))
      const message=!common.length?"None of the five slots contains A for both recipients. More weight on the samples cannot recover that option in this list." :
        !correct?"The proposal tries a shared source more often than its exposure rate suggests. Leaving out the correction lets that preference distort the answer." :
        !step?"The square at A / A represents "+common.length+" slots. Each counts separately. With the sequences set aside, the exposure model gives A very little support." :
        power===1?"A match at eight sites now carries its full weight. This is one choice among five slots. The exact reference averages over every possible pair at these dates." :
        "The matches increase the weight on A for both recipients. Keep the same five slots as the evidence changes. O and Out mean separate introductions from outside."
      stage(root,step,levels.length,"Weight "+show(power,2),message)
      set(root,"table",table("Weights within the list",["C / D","Exposure","Proposal","Sequence factor","Share"],
        rows.map(r=>[r.name,frac(r.p,5),frac(r.q,4),show(r.match,2),frac(r.weight/total,4)]))+
        '<p class="pg-note">Multiply the exposure probability by the sequence factor. Divide by the proposal probability, then divide each result by the sum over the five slots. O and Out mean outside.</p>')
    })
    for(const key of ["pairs","correction"])el(root,key).onchange=reset
    if(figures?.shared_source) sharedSource(el(root,"shared"),figures.shared_source)
  }

  function sharedSource(root,reference){
    const chanceGivenEarly=reference.both/reference.early
    root.innerHTML='<p>A had no observations and could have acquired infection after C. A can be a common source only if A was already infectious before C. Both options below sum over all compatible parent pairs in each history when reporting the answer.</p>'+
      '<div class="pg-form">'+select("When to use the matching sequences","fit",[
        ["report","Only when reporting"],["both","While fitting and reporting"]])+'</div>'+
      '<div data-part="result" aria-live="polite" aria-atomic="true"></div>'
    function draw(){
      const duringFit=val(root,"fit")==="both"
      const early=duringFit?reference.early:reference.early_without_sequences
      const both=early*chanceGivenEarly
      const why=duringFit?
        "Adding up the support for the possible pairs during fitting gives more weight to histories where A was infectious before C. These histories can explain the sequence match through a common source." :
        "Fitting with dates alone gives less weight to early infections in A. The report uses the match to compare parents within each history. The weights of those histories still come from the dates alone."
      set(root,"result",`<div class="pg-history-share">
        <div class="pg-row"><strong>A was infectious before C</strong><span>${frac(early)}</span></div>
        <meter min="0" max="1" value="${early}" aria-label="Share of fitted histories where A was infectious before C">${frac(early)}</meter>
        </div><div class="pg-stats">${stats([
          ["A infected both, given A was infectious early",frac(chanceGivenEarly),"Conditional probability","teal"],
          ["A infected both, across all histories",frac(both),"Early share × conditional probability","rust"]
        ])}</div><p class="pg-stage">${why}</p>
        <p class="pg-small">These are exact calculations for the example. A fit that fully explores retained parents can also recover the answer from all the evidence.</p>`)
    }
    el(root,"fit").onchange=draw
    draw()
  }

  function particles(root){
    root.innerHTML=title("Eight starting particles","Which histories survive resampling?")+
      '<div class="pg-form">'+select("Two possible sources","origin",[
        ["outside","A or outside exposure"],["local","A or B, equally likely"]])+
      select("How to handle the sources","copy",[
        ["yes","Resample below 4.8"],["no","Keep the weights"],["sum","Sum over all four pairs"]])+'</div>'+
      wrap("key","pg-legend")+wrap("plot","pg-figure")+wrap("numbers","pg-stats")+
      steps()+details("table","Read the numbers")
    const factor=(1+3*Math.exp(-.02*3.5))**8
    const pct=p=>p>0&&p<.001 ? (100*p).toPrecision(2)+"%" : frac(p)
    const reset=walk(root,6,step=>{
      const outside=val(root,"origin")==="outside", copy=val(root,"copy")==="yes"
      const alt=outside?"X":"B", boost=outside?Math.sqrt(factor):1
      const names=["AA","A"+alt,alt+"A",alt+alt]
      const prior=[1,boost,boost,boost*boost]
      const genetic=[factor,1,1,outside?1:factor]
      const initial=range(0,7).map(i=>({id:i,k:Math.floor(i/2),w:1/8}))
      const power=[0,0,0,.5,.5,1][step]
      const exact=prior.map((v,i)=>v*genetic[i]**power)
      if(val(root,"copy")==="sum"){
        const total=exact.reduce((a,b)=>a+b,0)
        return summedParents(root,step,initial,names,exact.map(x=>step ? x/total : .25),outside,pct)
      }
      function weigh(rows,factors){
        const sum=rows.reduce((a,r)=>a+r.w*factors[r.k],0)
        return rows.map(r=>({...r,w:r.w*factors[r.k]/sum}))
      }
      const ess=rows=>1/rows.reduce((a,r)=>a+r.w*r.w,0)
      let copied=false
      function resample(rows){
        copied=copy&&ess(rows)<4.8
        if(!copied)return rows
        // The same offset keeps the classroom comparison reproducible.
        let j=0, cdf=rows[0].w
        return rows.map((_,i)=>{
          while(j<7&&(i+.4)/8>=cdf)cdf+=rows[++j].w
          return {...rows[j],w:1/8}
        })
      }
      let rows=initial
      if(step>0)rows=weigh(rows,prior)
      if(step>1)rows=resample(rows)
      if(step>2)rows=weigh(rows,genetic.map(Math.sqrt))
      if(step>3)rows=resample(rows)
      if(step>4)rows=weigh(rows,genetic.map(Math.sqrt))
      const count=new Set(rows.map(r=>r.id)).size
      const prob=rows.reduce((a,r)=>a+(r.k===0?r.w:0),0)
      const truth=step ? exact[0]/exact.reduce((a,b)=>a+b,0) : .25
      const w=wChart(root), x=58, end=Math.max(104,.38*w), start=end+54, width=w-start-66
      const y=i=>44+30*i
      const shade=k=>k===0?"blue":k===3?"rust":"teal"
      let art=text(2,16,"Start","start","label")+text(end,16,"Now","start","label")+
              text(w-2,16,"Weight","end","label")
      initial.forEach(r=>{
        art+=text(2,y(r.id)+4,(r.id+1)+"  "+names[r.k])
        if(!rows.some(s=>s.id===r.id))art+=line(1,y(r.id),x-9,y(r.id),"ink",1.5)
      })
      rows.forEach((r,i)=>{
        const ink=shade(r.k)
        art+=line(x,y(r.id),end-7,y(i),ink,2)+dot(x,y(r.id),3,ink)+
             text(end,y(i)+4,(r.id+1)+"  "+names[r.k])+
             line(start,y(i),start+width,y(i),"rule",1.5)+
             rect(start,y(i)-5,width*r.w,10,ink)+text(w-2,y(i)+4,pct(r.w),"end")
      })
      set(root,"key","Letters give the sources for C and D in order. "+
        (outside?"X means an outside introduction.":"AB means A infected C and B infected D.")+
        " Each number identifies a starting history.")
      set(root,"plot",svg(w,274,"Eight histories and their current weights. Lines connect copies to each original. "+count+" originals remain.",art))
      set(root,"numbers",stats([["Originals left",count+" of 8","Follow the numbered lines"],
        ["Effective size",show(ess(rows),1),"From the current weights","teal"],
        ["Both from A",pct(prob),(step?"Exact at this stage ":"Starting share ")+pct(truth),"rust"]]))
      const decision=copied ? "Copy the histories with more weight. Reset every copy to one eighth. The effective size returns to eight, but we have only "+count+" distinct starting histories." :
        !copy ? "Keep every history with its current weight. No one is lost from the comparison." :
        "The effective size is above the threshold, so keep these histories and their current weights."
      const parts=[
        ["Start with a balanced set","We put two histories at each of the four possible assignments. Equal starting weights let us see each correction separately."],
        ["Account for exposure",outside?"Before seeing the sequences, an outside introduction is about 208 times as likely as infection from A for each case. Most of the weight now sits on XX.":"The four source assignments have equal support before seeing the sequences."],
        ["Check the weights",decision],
        ["Add half the sequence evidence","Multiply each weight by the square root of its sequence likelihood, then make the weights sum to one."],
        ["Check the weights again",decision],
        ["Add the remaining evidence",outside&&copy ?
          "The shared local parent has disappeared. The eight copies agree, yet the exact chance of AA is nearly 50%. Keep the weights and replay to see why this happened." :
          "Compare the weighted result with the exact probability. Change the exposure or resampling rule and try again. Here we have left out the moves that could bring a lost source back."]]
      stage(root,step,parts.length,...parts[step])
      set(root,"table",table("Contribution of each original history",["Original","Sources","Copies","Total weight"],
        initial.map(r=>{
          const descendants=rows.filter(s=>s.id===r.id)
          return [r.id+1,names[r.k],descendants.length,pct(descendants.reduce((a,s)=>a+s.w,0))]
        })))
    },4600)
    root.addEventListener("change",reset)
  }

  function intermediary(root){
    root.innerHTML=title("Two negative tests · One missed visit","Could A have passed infection from C to B?")+
      '<div class="pg-form">'+select("Sequence information","evidence",[
        ["one","Only B sampled"],["match","C and B match at one site",true],
        ["different","C and B differ at one site"]])+'</div>'+
      legend([["○","blue","B and C"],["◌","teal","A, no sequence"],["□","rust","X, outside exposure"]])+
      wrap("plot","pg-figure")+
      '<div class="pg-legend">Test sensitivity when A is infectious</div>'+
      scrub(root,40,100,80,"Sensitivity in percent")+wrap("numbers","pg-stats")+
      '<div class="pg-stage" data-part="explain" aria-live="polite"></div>'+
      details("table","Compare the three sampling situations")
    function draw(){
      const evidence=val(root,"evidence"),s=+val(root,"cursor")
      const answers=key=>figures.intermediary[key][s-40]
      const {ever,infectious,from_A,from_C,intermediary:via}=answers(evidence)
      const w=wChart(root),x=126,bar=w-x-58
      const other=1-from_A-from_C
      const paths=["CB","CAB","XAB","XB"]
      const probs=[from_C,via,from_A-via,other]
      let art=""
      paths.forEach((path,k)=>{
        const y=24+51*k
        const highlight=path==="CAB", ink=highlight?"teal":path[0]==="X"?"rust":"blue"
        const nodes=path.length===3?[16,59,102]:[16,102]
        nodes.forEach((at,i)=>{
          const name=path[i], edge=name==="X"?"rust":name==="A"?"teal":"blue"
          if(i){
            const tip=at-16
            art+=line(nodes[i-1]+14,y,tip,y,"ink",1.5)+
              curve([[tip-5,y-4],[tip,y],[tip-5,y+4]],"ink",1.5)
          }
          const outline='stroke="var(--'+edge+')" stroke-width="2.3"'
          art+=(name==="X"?rect(at-13,y-13,26,26,"paper",outline):
            dot(at,y,13,"paper",outline+(name==="A"?' stroke-dasharray="4 2"':"")))+
            text(at,y+5,name,"middle","label")
        })
        art+=line(x,y,x+bar,y,"rule",2)+rect(x,y-6,bar*probs[k],12,ink)+
          text(w-3,y+4,frac(probs[k]),"end",highlight?"label":"")
      })
      const label=paths.map((p,i)=>p.split("").join(" to ")+" "+frac(probs[i])).join(". ")
      set(root,"plot",svg(w,204,label,art))
      set(root,"readout",s+"%")
      el(root,"cursor").setAttribute("aria-valuetext",s+" percent sensitivity")
      set(root,"numbers",stats([["A ever infected",frac(ever),"Before the end"],
        ["A infectious",frac(infectious),"At the final visit","rust"],
        ["C → A → B",frac(via),"The episode linked to B","teal"]]))
      const start=answers("one")
      set(root,"explain",evidence==="one"?
        "With one sample there is no comparison of bases. The timing, the two test results and the time B remained susceptible still provide evidence.":
        "The chance that C infected B directly changes from "+frac(start.from_C)+" to "+frac(from_C)+
        ". The chance of transmission through A changes from "+frac(start.intermediary)+" to "+frac(via)+
        ". A could have recovered in time for a negative test.")
      set(root,"table",table("Exact probabilities at "+s+"% sensitivity",["Route","Only B","Match","Differ"],
        paths.map((path,i)=>[path.split("").join(" → "),...["one","match","different"].map(key=>{
          const a=answers(key)
          return frac([a.from_C,a.intermediary,a.from_A-a.intermediary,1-a.from_C-a.from_A][i])
        })])))
    }
    animateCursor(root,draw,180)
  }

  function overlap(root){
    root.innerHTML=title("Eight example histories per chain","Do the chains agree on introductions?")+
      legend([["●","blue","A infected this person"],["□","rust","Infection from outside"]])+
      wrap("plot","pg-figure")+
      '<div class="pg-legend">Draws where B and C have the same origin in chain 2</div>'+
      scrub(root,0,4,0,"Number of pairs of draws with matching origins")+
      wrap("numbers","pg-stats")+
      '<div data-part="explain" aria-live="polite" class="pg-stage"></div>'+
      details("table","Read the histories and count probabilities")
    function draw(){
      const same=2*Number(val(root,"cursor"))
      set(root,"readout",same+" of 8")
      el(root,"cursor").setAttribute("aria-valuetext",same+" of 8 histories")
      const w=wChart(root), step=(w-76)/8
      const xpos=j=>68+(j+.5)*step
      const mark=(x,y,external)=>external ?
        rect(x-5,y-5,10,10,"paper",'style="fill:none;stroke:var(--rust);stroke-width:2.7"') :
        dot(x,y,6,"blue")
      let art="", rows=[], counts=[]
      for(let c=0;c<2;c++){
        const y=18+122*c
        let frequency=[0,0,0]
        art+=text(4,y,"Chain "+(c+1),"start","label")+
          text(4,y+27,"B")+text(4,y+50,"C")+text(4,y+84,"Count","start","label")+
          line(0,y+64,w,y+64)
        for(let j=0;j<8;j++){
          const b=j%2===1, other=c===0||j<same ? b : !b, k=1+Number(b)+Number(other)
          frequency[k-1]++
          rows.push([(c+1)+" / "+(j+1),b?"Outside":"A",other?"Outside":"A",k])
          const x=xpos(j)
          art+=text(x,y,j+1,"middle","note")+mark(x,y+22,b)+mark(x,y+45,other)+
               text(x,y+84,k,"middle","label")
        }
        counts.push(frequency.map(n=>n/8))
      }
      const mass=counts[0].reduce((sum,n,i)=>sum+Math.min(n,counts[1][i]),0)
      const label="Chain 1 alternates between one and three introductions. Chain 2 has two introductions in "+(8-same)+" of eight draws."
      set(root,"plot",svg(w,236,label,art))
      set(root,"numbers",stats([["Outside for each","50%","B and C separately"],
        ["Mean count","2","Both chains","teal"],["Count overlap",frac(mass,0),"Between the two chains","rust"]]))
      set(root,"explain",same===0 ?
        "One chain alternates between one and three introductions. The other always has two. Their averages agree even though no count occurs in both chains." :
        same===8 ? "The two chains now have identical distributions. We still need to check whether they explored all the possibilities." :
        "Chain 2 has one introduction in "+same/2+" draws, two in "+(8-same)+" and three in "+same/2+". Only the first and last groups overlap with chain 1.")
      set(root,"table",table("How often does each count occur?",["Count","Chain 1","Chain 2"],
        [0,1,2].map(i=>[i+1,frac(counts[0][i]),frac(counts[1][i])]))+
        table("Sources in each history",["Chain / draw","B","C","Count"],rows))
    }
    animateCursor(root,draw,1700)
  }

  function origins(root){
    root.innerHTML=title("Two introductions or one shared source?","How often can the sampler switch?")+
      '<div class="pg-form">'+slider("Outside rate per person per day","risk",10,100,56)+
        slider("Clock λ for two outside sources","clock",2,60,15)+
      '</div>'+wrap("plot","pg-figure")+
      legend([["━","blue","B and C from outside"],["┄","rust","Both from A, with the clock change"],["▥","teal","Overlap"]])+
      '<div class="pg-legend">Change the multiplier for the proposed clock</div>'+
      scrub(root,10,60,26,"Clock multiplier")+
      wrap("numbers","pg-stats")+'<div data-part="explain" aria-live="polite" class="pg-stage"></div>'+
      '<div class="pg-actions">'+button("reset","Restore the example")+button("fixed","Keep the clock unchanged")+'</div>'+
      details("table","Check the probabilities for all six trees")
    function draw(){
      const c=+val(root,"cursor")/20, m=+val(root,"clock")/100, risk=+val(root,"risk")/100
      for(const [key,value] of [["clock",m],["risk",risk]]){
        set(root,key+"Value",show(value))
        el(root,key).setAttribute("aria-valuetext",show(value)+" per day")
      }
      set(root,"readout","× "+show(c))
      el(root,"cursor").setAttribute("aria-valuetext","times "+show(c))
      // One match and one mismatch. The common factor 1/256 cancels.
      // Integrating with Gamma(2, 0.1) gives the mass of each topology.
      const mass=d=>1+2/(1+.1*d)**2-3/(1+.2*d)**2
      const trees=[]
      for(const [first,a] of [["Outside",risk],["A",.8]]){
        for(const [second,b] of [["Outside",risk],["A",.4],["B",.1]]){
          const d=second==="B"?1.5:first==="A"&&second==="A"?3.5:10.5
          trees.push({first,second,d,weight:a*b*mass(d)})
        }
      }
      const total=trees.reduce((s,r)=>s+r.weight,0)
      const density=(rate,d)=>{
        const p=Math.exp(-rate*d)
        return (1+3*p)*(-Math.expm1(-rate*d))*100*rate*Math.exp(-10*rate)/total
      }
      const outside=v=>risk*risk*density(v,10.5)
      // Plot both densities per unit of the original clock.
      const linked=v=>.8*.4*c*density(c*v,3.5)
      const forward=Math.min(1,linked(m)/outside(m)), reverse=Math.min(1,outside(m)/linked(m))
      // Each direction contributes the area under the lower curve.
      // Integrate further than the plot. At 4/day the outside tail is negligible.
      const h=.0005
      let overlap=0
      for(let i=0;i<8000;i++){
        const u=h*(i+.5)
        overlap+=h*Math.min(outside(u),linked(u))
      }
      const w=wChart(root), left=37, right=w-14, base=186
      const xs=range(0,240).map(i=>i/300), top=Math.max(...xs.map(outside),...xs.map(linked))
      const unit=top<=1?Math.ceil(top*10)/10:Math.ceil(top)
      const X=v=>left+(right-left)*v/.8, Y=v=>base-146*v/unit
      let img=text(4,17,"Probability density", "start","label")
      for(const v of [0,unit/2,unit]){
        img+=line(left,Y(v),right,Y(v),"rule")+text(left-5,Y(v)+4,+v.toFixed(2),"end","note")
      }
      for(let i=0;i<=4;i++) img+=text(X(i/5),207,show(i/5,1),"middle","note")
      img+=text((left+right)/2,230,"Clock λ per day if both are outside","middle")
      const shape=[[left,base],...xs.map(t=>[X(t),Y(Math.min(outside(t),linked(t)))]),[right,base]]
      img+='<polygon fill="var(--teal)" opacity=".26" points="'+shape.map(x=>x.join(",")).join(" ")+'"/>'
      img+=curve(xs.map(t=>[X(t),Y(outside(t))]),"blue",2.6)
      img+=curve(xs.map(t=>[X(t),Y(linked(t))]),"rust",2.6,'stroke-dasharray="6 4"')
      img+=line(X(m),25,X(m),base,"axis",1.5)+dot(X(m),Y(outside(m)),5)
      img+=rect(X(m)-4,Y(linked(m))-4,8,8,"rust",'stroke="var(--panel)"')
      set(root,"plot",svg(w,244,"The two curves are on the same clock scale. At the marked clock, acceptance is "+
          frac(forward)+" towards the shared source and "+frac(reverse)+" going back. The shaded overlap gives "+
          frac(overlap)+" of all attempts in each direction.",img))
      set(root,"numbers",stats([
        ["Accept both from A",frac(forward),"at λ = "+show(m)],
        ["Accept both outside",frac(reverse),"at λ = "+show(m*c,3),"rust"],
        ["Changes at equilibrium",frac(2*overlap),"in either direction, over all trees","teal"]
      ]))
      set(root,"explain","The chance that A infected both people is <b>"+frac(trees[4].weight/total)+
        "</b>. The chance that both came from outside is <b>"+frac(trees[0].weight/total)+
        "</b>. Only these two trees can switch in this step. Change the multiplier. Watch the shaded overlap change while these probabilities stay fixed.")
      set(root,"table",table("Sources for the two later cases, averaged over the clock",
        ["Source of B","Source of C","Days between samples along the tree","Probability"],
        trees.map(t=>[t.first,t.second,show(t.d,1),frac(t.weight/total,2)])))
    }
    animateCursor(root,draw,220)
    el(root,"fixed").onclick=()=>{el(root,"cursor").value=20; root.dispatchEvent(new Event("pg-pause")); draw()}
    el(root,"reset").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      el(root,"risk").value=56
      el(root,"clock").value=15
      el(root,"cursor").value=26
      draw()
    }
  }

  function lineage(root){
    root.innerHTML=title("Reinfection","Can three samples date A’s second infection?")+
      '<div class="pg-form">'+select("Clock parameter λ per day","clock",
        [[0.03,"0.03"],[0.1,"0.1"],[0.3,"0.3",true],[1,"1.0"]])+'</div>'+
      wrap("plot","pg-figure")+
      legend([["━","blue","Infectious"],["┄","teal","Latent"],["●","purple","Sample"],["↓","rust","Transmission"]])+
      scrub(root,25,45,40,"Day B infects A, in tenths of a day")+
      wrap("numbers","pg-stats")+
      '<div class="pg-stage" data-part="explain" aria-live="polite" aria-atomic="true"></div>'+
      '<div class="pg-actions">'+button("reset","Restore day 4 and λ = 0.3")+'</div>'+
      details("table","Follow the three samples and check the scores")
    function draw(){
      const u=+val(root,"cursor")/10, rate=+val(root,"clock")
      const w=wChart(root), x=d=>36+(w-50)*d/7
      const sample=(d,y)=>dot(x(d),y,6,"purple",'stroke="var(--panel)" stroke-width="1.8"')
      const transmit=(d,y1,y2)=>{
        const X=x(d), tip=y2-9
        return line(X,y1+8,X,tip,"rust",2.5)+
          curve([[X-5,tip-7],[X,tip],[X+5,tip-7]],"rust",2.5)
      }
      const period=(a,b,c,y)=>{
        let bar=a<b?line(x(a),y,x(b),y,"teal",5,'stroke-dasharray="6 3"'):""
        return bar+line(x(b),y,x(c),y,"blue",6)
      }
      let body=text(2,18,"1   Who was infected when?")
      for(const d of range(0,7)){
        body+=line(x(d),30,x(d),202,"rule",1,'stroke-dasharray="3 5"')
        body+=text(x(d),221,d,"middle")
      }
      body+=text(1,221,"Day")
      for(const [id,y] of [["A₁",61],["B",113],["A₂",165]]) body+=text(4,y+5,id)
      body+=period(0,0,2,61)+period(1,1.5,7,113)+period(u,5,7,165)
      body+=transmit(1,61,113)+transmit(u,113,165)
      body+=text(x(u)+9,141,"Day "+show(u,1))
      for(const [d,y,id] of [[1,61,11],[4.5,165,80],[6,165,81]]){
        body+=sample(d,y)+text(x(d),y===61?46:y+25,id,"middle")
      }
      // The lineage changes host at u without branching into two sampled
      // lineages. It spans 3.5 days between samples 11 and 80 for every u.
      body+=text(2,257,"2   One line of ancestry")
      const y=301
      body+=line(x(1),y,x(6),y,"ink",4)+line(x(u),y+8,x(u),y+19,"rust",2)
      body+=text(x(u),y+35,"B → A","middle")
      for(const [d,id] of [[1,11],[4.5,80],[6,81]])
        body+=sample(d,y)+text(x(d),y-14,id,"middle")
      const label="A infects B on day 1. B infects A on day "+show(u,1)+". The three numbered samples stay at days 1, 4.5 and 6 on one line of ancestry."
      set(root,"plot",svg(w,349,label,body))
      set(root,"readout","Day "+show(u,1))
      el(root,"cursor").setAttribute("aria-valuetext","Day "+show(u,1))
      function logBranch(t){
        const difference=-Math.expm1(-rate*t)/4
        return 3*Math.log1p(-3*difference)+Math.log(difference)
      }
      const genetic=-4*Math.log(4)+logBranch(3.5)+logBranch(1.5)
      const survival=1.7+1.5*.5+.5+1.7*(u-2)+1.5*(5-u)+2
      const epidemic=2*Math.log(1.2)+Math.log(.5)-survival
      const source=-2*Math.log(1.2)
      const relative=Math.exp(-.2*(u-2.5))
      set(root,"numbers",stats([
        ["Samples 11 to 80","3.5 days",show(u-1,1)+" in B and "+show(4.5-u,1)+" in A","teal"],
        ["Genetic log likelihood",show(genetic,3),"At λ = "+show(rate,2)+" per day","purple"],
        ["Relative support",frac(relative),"Compared with day 2.5","rust"]
      ]))
      const detail=u===4.5?"Reinfection and sample 80 coincide. The new episode has already started. ":
        "The lineage returns to A "+show(4.5-u,1)+(4.5-u===1?" day":" days")+" before sample 80. "
      set(root,"explain",detail+"The total time between samples stays fixed. At this clock rate the sequences give equal support to all these dates. Waiting longer for reinfection is less likely under the epidemic model.")
      set(root,"table",table("One host and two episodes",["Sample","Day","Episode","Sequence"],
        [["11","1","First","AACG"],["80","4.5","Second","ACCG"],["81","6","Second","ACCU"]])+
        table("Log scores at the selected date",["Contribution","Value"],[
          ["Epidemic",show(epidemic,6)],["Sources",show(source,6)],["Genetic",show(genetic,6)],
          ["Sum",show(epidemic+source+genetic,6)]]))
    }
    animateCursor(root,draw,480)
    el(root,"reset").onclick=()=>{
      root.dispatchEvent(new Event("pg-pause"))
      el(root,"clock").value=0.3
      el(root,"cursor").value=40
      draw()
    }
  }

  function setUp(){
    const activities={status, interaction, exposure, renewal, moves, rates, order, reports, coverage, bridge, planner, duration, household, ancestry, sources, notifications, contacts, panels, ward, traces, voyages, overlap, origins, temper, spacing, parentPool, pairPool, particles, intermediary, lineage}
    const areas=all(document,".pg-lab")
    const pause=()=>areas.forEach(r=>r.dispatchEvent(new Event("pg-pause")))
    const lessons=all(document,"[data-lesson]")
    const reader=one(document,"body.pg-reader")
    function mount(root){
      if(root.dataset.ready) return
      const build=activities[root.dataset.activity]
      if(!build) return
      if(!figures&&["moves","renewal","planner","household","notifications","contacts","ward","voyages","intermediary"].includes(root.dataset.activity)){
        root.textContent="The example data are unavailable. Rebuild the manual or use the self-contained presentation."
        return
      }
      root.dataset.ready="true"
      build(root)
    }
    if(lessons.length&&reader){
      const to=el(reader,"lesson"), prev=el(reader,"previous"), next=el(reader,"following")
      const slugs=lessons.map(s=>s.dataset.lesson)
      const name=i=>one(lessons[i],"h2").textContent
      to.innerHTML=slugs.map((slug,i)=>`<option value="${i}">${i+1}. ${name(i)}</option>`).join("")
      let current=0
      const go=index=>{if(index>=0&&index<slugs.length) location.hash=slugs[index]}
      function render(){
        pause()
        current=Math.max(0,slugs.indexOf(location.hash.slice(1)))
        to.value=current
        prev.disabled=current===0
        next.disabled=current===slugs.length-1
        lessons.forEach((s,i)=>{
          s.hidden=current!==i
          if(!s.hidden) all(s,".pg-lab").forEach(mount)
        })
        set(reader,"position","Lesson "+(current+1)+" of "+lessons.length+" · "+lessons[current].dataset.topic)
        document.title=name(current)+" | Pathogen.jl"
      }
      window.addEventListener("hashchange",()=>{
        render()
        const title=one(lessons[current],"h2")
        title.focus({preventScroll:true})
        one(reader,".pg-nav").scrollIntoView({block:"start"})
      })
      window.addEventListener("beforeprint",()=>areas.forEach(mount))
      to.onchange=()=>go(+to.value)
      prev.onclick=()=>go(current-1)
      next.onclick=()=>go(current+1)
      document.addEventListener("keydown",e=>{
        if(e.altKey||e.metaKey||e.ctrlKey||e.shiftKey||
           e.target.closest("select,input,button,a,summary,[contenteditable]")) return
        if(["ArrowRight","ArrowLeft"].includes(e.key)) {
          e.preventDefault()
          go(current+(e.key==="ArrowRight"?1:-1))
        }
      })
      render()
    } else areas.forEach(mount)
    // Keep wide Julia output and tables reachable from the keyboard.
    const article=one(document,"#documenter-page")
    if(article){
      // Documenter places a self-link inside each disclosure control.
      // Keep the heading as one keyboard target and the link as another.
      for(const link of all(article,"details.docstring > summary[id] > a.docstring-binding")){
        const heading=link.parentElement
        const section=one(heading.parentElement,"section")
        if(!section || link.getAttribute("href")!=="#"+heading.id) continue
        const name=link.textContent
        const label=document.createElement("span")
        label.className="docstring-binding"
        label.append(...link.childNodes)
        link.replaceWith(label)
        link.className="pg-definition-link"
        link.textContent="Permalink"
        link.setAttribute("aria-label","Permalink to "+name)
        section.append(link)
      }
      function updateScrollTargets(){
        for(const x of all(article,"pre, pre code, table, .katex-display")){
          if(x.hasAttribute("tabindex")&&!x.hasAttribute("data-pg-scroll")) continue
          if(x.clientWidth && x.scrollWidth>x.clientWidth+1 &&
             /^(auto|scroll)$/.test(getComputedStyle(x).overflowX)){
            x.dataset.pgScroll=""
            x.tabIndex=0
          } else if(x.hasAttribute("data-pg-scroll")){
            x.removeAttribute("tabindex")
            x.removeAttribute("data-pg-scroll")
          }
        }
      }
      window.addEventListener("load",updateScrollTargets)
      window.addEventListener("resize",updateScrollTargets)
      article.addEventListener("toggle",updateScrollTargets,true)
      if(document.fonts) document.fonts.ready.then(updateScrollTargets)
      updateScrollTargets()
    }
    const gifs=all(document,"button.pg-gif")
    for(const b of gifs) {
      const img=one(b.parentNode,"img")
      const still=img.getAttribute("src")
      b.hidden=false
      b.onclick=()=>{
        const restart=b.getAttribute("aria-pressed")!=="true"
        img.src=restart?b.dataset.movie:still
        b.textContent=restart?"Show still frame":"Play animation"
        b.setAttribute("aria-pressed",String(restart))
      }
    }
    document.addEventListener("keydown",e=>{
      if(e.key==="Escape"){
        pause()
        for(const b of gifs) if(b.getAttribute("aria-pressed")==="true") b.click()
      }
    })
  }
  if(document.readyState==="loading") document.addEventListener("DOMContentLoaded",setUp)
  else setUp()
})()
