#let folio(n) = if n < 10 { "0" + str(n) } else { str(n) }
#let rev = "5d8c7a210cacedc9a58b882197a08f176b1140f3"
#let ink = rgb("#182847")
#let blue = rgb("#304ba4")
#let mint = rgb("#d7f3e8")
#let pine = rgb("#006653")
#let frost = rgb("#e9eefb")
#let red = rgb("#92371c")
#let peach = rgb("#ffe7d7")
#let gray = rgb("#4b5b72")
#let rule = rgb("#c7d1e1")
#let tag(t) = text(9pt,tracking:0.85pt,weight:"bold",fill:blue,upper(t))
#let book(body) = {
  set document(title:"Float3109s.jl | Julia software design",description:"An illustrated guide to specialization, ownership and numerical kernels.")
  set page(width:820pt,height:572pt,margin:(x:38pt,y:43pt),
    header:context [#tag("Float3109s.jl") #h(9pt) #text(size:9pt,fill:gray)[JULIA SOFTWARE DESIGN] #h(1fr) #text(size:9pt,fill:gray)[SOURCE  /  #rev.slice(0,7)] #h(12pt) #tag(folio(counter(page).get().first()))],
    footer:context [#line(length:100%,stroke:0.6pt+rule) #v(3pt)
      #text(9pt,fill:gray)[#if counter(page).get().first() > 1 {link((page:1,x:0pt,y:0pt))[Return to map]} else {[Select a topic to navigate]} #h(1fr) Float3109s.jl     /     Engineering guide]])
  set text(font:"Source Sans 3",size:12.9pt,fill:ink,lang:"en")
  set par(leading:0.51em,spacing:0.76em)
  show heading.where(level:1):it=>block(above:0pt,below:8pt,text(28pt,weight:"bold",it.body))
  show heading.where(level:2):it=>block(above:12pt,below:5pt,text(15pt,weight:"bold",fill:pine,it.body))
  show raw:set text(font:"DejaVu Sans Mono",size:0.84em)
  show raw.where(block:true):it=>block(width:100%,inset:10pt,fill:rgb("#f2f5fa"),radius:4pt,it)
  show link:set text(fill:blue)
  body
}
#let section(title,lead) = {
  pagebreak(weak:true)
  heading(level:1,title)
  text(14pt,fill:gray,lead)
  v(12pt)
}
#let cols(a,b) = grid(columns:(438pt,1fr),gutter:25pt,a,b)
#let boxy(t,kind:0,h:38pt) = block(width:100%,height:h,inset:3pt,radius:4pt,
  fill:(frost,mint,peach,ink).at(kind),
  text(size:12pt,weight:"semibold",fill:(blue,pine,red,white).at(kind),align(center+horizon,t)))
#let arr = align(center+horizon,text(17pt,fill:gray)[→])
#let down = block(height:21pt,spacing:0pt,width:100%,align(center+horizon,text(15pt,fill:gray)[↓]))
#let flow(..items) = {
  let xs=items.pos()
  grid(columns: (1fr,25pt)*(xs.len()-1)+(1fr,),align:horizon,
    ..xs.intersperse(arr))
}
#let fig(title,body) = block(width:100%,inset:11pt,radius:6pt,stroke:0.7pt+rule)[
  #set block(spacing:0pt)
  #tag(title)
  #v(8pt)
  #body
]
#let note(t) = block(width:100%,fill:mint,inset:10pt,radius:4pt,text(fill:pine,size:11.9pt,t))
#let src(..paths) = {
  v(1fr)
  block(width:100%)[#tag("Trace") #h(9pt) #text(10.5pt)[#paths.pos().map(p=>link("https://github.com/JeffreySarnoff/Float3109s.jl/blob/"+rev+"/"+p,raw(p))).join([  ·  ])]]
}
#let sample(name) = raw(read("walkthrough.jl").split("# -- "+name+"\n").at(1).split("# -- ").first().trim(),lang:"julia",block:true)
#let lane(values,kind:0) = grid(columns:(1fr,)*values.len(),gutter:3pt,
  ..values.enumerate().map(((i,x))=>boxy(x,kind:if type(kind)==array {kind.at(i)} else {kind},h:29pt)))
