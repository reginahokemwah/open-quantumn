"""Compose a three-page report of the fixed reference experiment."""
from pathlib import Path
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, Color
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas
import matplotlib

from .figures import INK, TEAL, SUB

W,H = A4
M = 45
R = W - M
WIDTH = R - M
RULE = "#c5d6d9"
PAPER = "#edf5f4"
TITLE = "Numerical Simulation of Entanglement Dynamics in Open Quantum Systems"


def build(data, results, path):
    fonts = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    for name, face in [("Body","DejaVuSans"),("Bold","DejaVuSans-Bold"),
                       ("Title","DejaVuSerif"),("Mono","DejaVuSansMono")]:
        fm.registerFont(TTFont(name,str(fonts/(face+".ttf"))))
    c=Canvas(str(path), pagesize=A4, pageCompression=1, invariant=True)
    c.setTitle(TITLE)
    c.setAuthor("Computational demonstration")
    c.setSubject("Entanglement across the central cut of a dephasing XX chain")

    def text(x,y,s,size=10,font="Body",color=INK,align="left"):
        length = fm.stringWidth(s,font,size)
        start=x if align=="left" else x-length if align=="right" else x-length/2
        if start < M-2 or start+length > R+2:
            raise ValueError(f"Text outside margins: {s}, length={length}")
        c.setFont(font,size)
        c.setFillColor(HexColor(color))
        c.drawString(start,H-y,s)

    def para(y,s,sz=10.4,lead=15.6,maxy=None,colour=SUB):
        line=""
        for word in s.split(" "):
            phrase=(line+" "+word).strip()
            if fm.stringWidth(phrase,"Body",sz)>WIDTH:
                text(M,y,line,sz,color=colour)
                y+=lead
                line=word
            else:
                line=phrase
        if line:
            text(M,y,line,sz,color=colour)
        if maxy is not None and y>maxy:
            raise ValueError(f"Paragraph ends at {y}, limit {maxy}: {line}")
        return y

    def line(x,y,x2,y2,color=RULE,w=.65):
        c.setLineWidth(w)
        c.setStrokeColor(HexColor(color))
        c.line(x,H-y,x2,H-y2)

    def box(x,y,w,h,color=PAPER):
        c.setFillColor(HexColor(color) if isinstance(color,str) else color)
        c.rect(x,H-y-h,w,h,stroke=0,fill=1)

    def image(y,name,aspect):
        c.drawImage(str(results/name),M,H-y-WIDTH*aspect,WIDTH,WIDTH*aspect)

    def frame(num,label):
        line(M,28,R,28,TEAL,2.4)
        text(M,46,"OPEN QUANTUM SYSTEMS    /    "+label,8,"Bold",TEAL)
        text(R,46,"NUMERICAL STUDY     %02d / 03"%num,8,"Bold",SUB,"right")
        line(M,795,R,795)
        text(M,813,"AI-assisted computational demonstration   /   Simulated data",8,"Body",SUB)
        text(R,813,"XX CHAIN     •     LOCAL DEPHASING",7.5,"Bold",TEAL,"right")

    def section(y,s):
        text(M,y,s,13,"Bold")

    def val(n,g,key="peak_log_negativity"):
        return next(r[key] for r in data["summary"] if r["n"]==n and r["rate"]==g)

    frame(1,"FINDINGS")
    text(M,90,"Numerical Simulation of Entanglement",24,"Title")
    text(M,120,"Dynamics in Open Quantum Systems",24,"Title")
    reduction=100*(1-val(8,.2)/val(8,0))
    para(150,f"In an eight-spin chain, local dephasing at γ/J = 0.2 reduced the largest sampled "
         f"logarithmic negativity by {reduction:.1f}%, from {val(8,0):.3f} to {val(8,.2):.3f}. "
         "The peak also arrived earlier, at Jt\u00a0=\u00a02.35 instead of 2.85.",11.1,16.7,188,INK)
    section(217,"How entanglement changes over time")
    image(227,"trajectories.png",3.58/8)
    para(469,"Figure 1. Eight spins, cut between sites 4 and 5. Dots mark the highest sample of each "
         "curve. Each run starts from the same alternating product state.",9.2,13.2,489)
    section(521,"Peak logarithmic negativity by chain length and noise")
    cols=[0,.05,.2,.5,1,2,4]
    xs=[M+42+(i+.5)*(WIDTH-42)/7 for i in range(7)]
    text(M,544,"N",9,"Bold",SUB)
    for x,g in zip(xs,cols):
        text(x,544,f"γ/J = {g:g}",8.4,"Bold",SUB,"center")
    for i,n in enumerate([2,4,6,8]):
        y=552+i*25
        text(M,y+16,str(n),10,"Bold")
        for x,g in zip(xs,cols):
            v=val(n,g)
            a=v/4
            shade=Color(.94-.94*a,.975-.57*a,.97-.59*a)
            box(x-(WIDTH-42)/14+1,y,(WIDTH-42)/7-2,23,shade)
            text(x,y+15.5,f"{v:.3f}",9.7,"Bold","#ffffff" if a>.56 else INK,"center")
    para(671,"The entries are maxima over 161 observations from Jt = 0 to 8, spaced by 0.05. "
         "Darker cells indicate larger peaks. A maximally entangled pair has a value of one.",9.2,13.2,692)
    para(718,"In isolation the peak grew from 1.000 to 3.711 as the chain grew from two to eight spins. "
         "At γ/J\u00a0=\u00a04, all four peaks lay between 0.27 and 0.29. The size dependence was weak at "
         "this rate over the simulated time window. These four sizes cannot establish a scaling law.",
         10.4,15.6,775,INK)
    c.showPage()

    frame(2,"MODEL")
    text(M,87,"What the noise changes",25,"Title")
    para(114,"The spins start in the product state |1010…⟩. Exchange moves excitations between "
         "neighbors. Local phase noise damps the coherences that link different spin configurations. "
         "The total excitation number stays fixed at N/2.",maxy=151)
    box(M,164,WIDTH,74)
    for i in range(8):
        x=M+49+i*(WIDTH-98)/7
        if i!=7:
            line(x+10,188,x+(WIDTH-98)/7-10,188,"#709593",1.2)
        c.setStrokeColor(HexColor(TEAL))
        c.setFillColor(HexColor(TEAL if i%2==0 else "#ffffff"))
        c.circle(x,H-188,10,fill=1,stroke=1)
        text(x,191.5,str(1-i%2),10,"Bold","#ffffff" if i%2==0 else TEAL,"center")
    c.setDash(3,2)
    line(W/2,169,W/2,208,"#AF562D",1.5)
    c.setDash()
    text(W/2,225,"The central cut divides the chain into two equal halves.",9.4,"Body",INK,"center")
    section(268,"Dynamics and measurement")
    text(M,292,"H = (J/2) Σⱼ (Xⱼ Xⱼ₊₁ + Yⱼ Yⱼ₊₁)              Lⱼ = √(γ/2) Zⱼ",12,"Body",TEAL)
    text(M,315,"dρ/dt = −i[H, ρ] + (γ/2) Σⱼ (Zⱼ ρ Zⱼ − ρ)",12,"Body",TEAL)
    para(340,"Here X, Y and Z are Pauli matrices and ℏ = 1. The exchange sum runs over N − 1 bonds "
         "with open ends. Each of the N sites has an independent dephasing channel. A matrix element "
         "between bit strings differing at d sites decays at rate γd from noise alone.",maxy=391)
    para(409,"To measure entanglement in a mixed state, we transpose one half of the density matrix "
         "and take the base-two logarithm of its trace norm [1]. A positive value certifies entanglement. "
         "Zero alone does not settle separability in general.",maxy=460)
    image(464,"occupation_purity.png",3.18/8)
    para(679,"Figure 2. For eight spins, imbalance measures memory of the initial pattern. Purity measures "
         "how mixed the entire state has become. Both panels use the same two rates.",9.2,13.2,701)
    para(727,"At Jt = 1, the strong-noise run retained a positive imbalance of 0.455 while the weaker-noise "
         "run had reversed sign to −0.274. The stronger noise preserved more of the original occupation "
         "pattern even as the state lost purity. Occupation memory and entanglement are distinct.",
         10.3,15.4,777,INK)
    c.showPage()

    frame(3,"VALIDATION")
    text(M,87,"How the calculation was checked",24,"Title")
    para(116,"The reference solver applies the exponential of the sparse Lindblad generator to the "
         "vectorized density matrix [2]. A second solver diagonalizes the exchange Hamiltonian and "
         "alternates exact half-steps of dephasing with full unitary steps [3].",maxy=161)
    section(186,"Halving the step reduced the error by a factor of four")
    para(208,"For N = 6 and γ/J = 0.5, we compared both solvers at 41 common times from Jt = 0 to 4. "
         "The largest state error fell from 0.00443 to 0.0000173. The measured order was 2.00.",maxy=242)
    image(243,"convergence.png",3.35/7.7)
    para(475,"Figure 3. Each point is the largest error on the comparison grid. Both axes use logarithmic "
         "scales. The splitting step h is independent of the output sampling interval.",9.2,13.2,499)
    section(524,"Independent checks")
    worst=max(x["max_abs_error"] for x in data["two_spin"])
    para(546,f"Two spins. Across seven rates, including critical damping, the largest absolute difference "
         f"from the analytic result was {worst*1e13:.2f} × 10⁻¹³. The tests also compare the reduced solver with a "
         "full four-spin evolution built independently from Pauli matrices.",10,14.5,582)
    para(601,"Physical states. Across 4,508 density matrices, trace and Hermiticity errors stayed below "
         "10⁻¹⁰. No eigenvalue was below −10⁻¹⁰. The solver used no clipping or renormalization.",10,14.5,631)
    para(642,"Sampling. At N = 8 and γ/J = 0.2, refining the output spacing from 0.05 to 0.0125 left the "
         "sampled peak unchanged to six decimals. A continuous maximum could lie between samples.",
         10,14.5,677)
    line(M,685,R,685)
    text(M,703,"METHOD REFERENCES",8.5,"Bold",TEAL)
    links=[
        ("[1]  G. Vidal and R. F. Werner (2002). A computable measure of entanglement.",
         "https://arxiv.org/abs/quant-ph/0102117"),
        ("[2]  A. H. Al-Mohy and N. J. Higham (2011). Matrix exponential action. DOI 10.1137/100788860.",
         "https://doi.org/10.1137/100788860"),
        ("[3]  G. Strang (1968). On the Construction and Comparison of Difference Schemes.",
         "https://doi.org/10.1137/0705041")]
    for i,(s,url) in enumerate(links):
        y=721+i*15
        text(M,y,s,8.4,"Body",TEAL)
        c.linkURL(url,(M,H-y-3,M+fm.stringWidth(s,"Body",8.4),H-y+10),relative=0)
    text(M,777,"Reproduce with python run.py from the project folder. See README.md for setup.",8.8,"Body",SUB)
    c.showPage()
    c.save()
