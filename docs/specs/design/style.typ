#let revision = "9d517fcf151524170787dda91db47be2ba751bdc"
#let ink = rgb("#112d43")
#let teal = rgb("#006c68")
#let dim = rgb("#446072")
#let pale = rgb("#e6f4f1")
#let paper = rgb("#f1f5f7")
#let rule = rgb("#c6d5da")
#let mono = "DejaVu Sans Mono"
#let label(body) = text(size: 8pt, weight: "bold", tracking: 0.8pt, fill: teal, body)
#let doc(body) = {
  set document(title: "Float3109s.jl — Software design", description: "Representations, conversion semantics, vector kernels and verification for small binary formats.")
  set page(paper: "a4", margin: (x: 20mm, top: 22mm, bottom: 22mm),
    header: context [
      #label[Float3109s.jl] #h(1fr) #text(8pt, fill: dim)[SOFTWARE DESIGN   /   JULIA]
      #v(3pt)
      #line(length: 100%, stroke: 0.6pt + rule)
    ],
    footer: context [
      #line(length: 100%, stroke: 0.6pt + rule)
      #v(4pt)
      #text(8.3pt,fill: dim)[Binary formats   /   Source revision #raw(revision.slice(0,7))]
      #h(1fr)#text(8.5pt,weight: "bold",fill: teal)[#counter(page).display("01")  /  #counter(page).final().first()]
    ])
  set text(font: ("Source Sans 3","Source Sans Pro","Libertinus Serif"),size: 12.1pt, fill: ink,lang: "en")
  set par(leading: 0.55em, spacing: 0.78em)
  set heading(numbering: none)
  show heading.where(level: 1): it => block(above: 0pt,below: 9pt, text(size: 26pt,weight: "bold",it.body))
  show heading.where(level: 2): it => block(above: 17pt,below: 7pt,text(size: 15pt,weight: "semibold",fill: teal,it.body))
  show raw: set text(font: mono, size: 0.85em)
  show raw.where(block: true): it => block(width: 100%,inset: 10pt,fill: paper,radius: 3pt,above: 7pt,below: 7pt, it)
  show link: set text(fill: teal)
  set table(stroke: none, inset: (x: 7pt,y: 6.5pt), fill: (x,y) => if y==0 {ink} else if calc.odd(y) {paper} else {rgb("#fafbfc")})
  show table.cell.where(y: 0): set text(fill:white,weight:"semibold")
  show table: set text(size:10.9pt)
  show table: set par(leading: 0.45em)
  show table: set block(above: 7pt,below: 8pt)
  body
}
#let start(n,topic,title,lead) = {
  pagebreak()
  label(n + "    /    " + upper(topic))
  v(5pt)
  heading(level:1,title)
  text(size:13.4pt,fill:dim,lead)
  v(3pt)
}
#let note(title,body) = block(fill:pale,width:100%,stroke:(left:2.5pt+teal),inset:10pt,above:11pt,below:8pt)[
  #text(weight:"bold",fill:teal,title) #h(4pt) #body
]
#let sources(..files) = {
  v(1fr)
  block(width:100%, above: 8pt)[
    #label[SOURCE FILES] #h(7pt)
    #text(size:9pt)[#files.pos().map(f=>link("https://github.com/JeffreySarnoff/Float3109s.jl/blob/"+revision+"/"+f, raw(f))).join([  ·  ])]
  ]
}
#let example(id) = {
  let s=read("examples.jl").split("# -- "+id+"\n").at(1).split("# -- ").first().trim()
  raw(s,lang:"julia",block:true)
}
