import subprocess,re,sys,os
S=0.265; LW=504.0; GAP=14
def bbox(f):
    out=subprocess.run(['gs','-q','-dNOPAUSE','-dBATCH','-sDEVICE=bbox',f],capture_output=True,text=True).stderr
    m=re.search(r'HiResBoundingBox: ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+)',out); x0,y0,x1,y1=map(float,m.groups()); return x1-x0,y1-y0,x0,y0
figs={1:['figS1A.pdf','figS1B.pdf'],2:['figS2A.pdf','figS2B.pdf','figS2C.pdf'],3:['figS3A.pdf','figS3B.pdf'],
      4:['figS4A.pdf','figS4C.pdf'],5:['figS5A.pdf','figS5B.pdf'],6:['figS6A.pdf','figS6B.pdf','figS6C.pdf'],7:['figS7A.pdf','figS7B.pdf','figS7C.pdf'],
      9:['fig3C.pdf','fig3E.pdf']}
res={}
for n,panels in figs.items():
    if not all(os.path.exists(p) for p in panels): print('skip',n,[p for p in panels if not os.path.exists(p)]); continue
    x=0; nodes=[]; letters=[]; tot=0
    for i,p in enumerate(panels):
        w,h,x0,y0=bbox(p)
        nodes.append(f'  \\node[anchor=north west,inner sep=0] at ({x:.1f},0) {{\\includegraphics{{{p}}}}};')
        letters.append(f'  \\node[anchor=north west,inner sep=0] at ({x+2:.1f},0) {{\\pl{{{"ABC"[i]}}}}};')
        x+=w+GAP
    tot=x-GAP
    tex="\\documentclass[tikz,border=0pt]{standalone}\n\\usepackage{graphicx}\n\\usepackage[scaled]{helvet}\n\\renewcommand{\\familydefault}{\\sfdefault}\n\\newcommand{\\pl}[1]{{\\fontsize{34}{34}\\selectfont\\bfseries #1}}\n\\begin{document}\n\\begin{tikzpicture}[x=1bp,y=-1bp]\n"+"\n".join(nodes+letters)+"\n\\end{tikzpicture}\n\\end{document}\n"
    open(f'comp_S{n}.tex','w').write(tex)
    subprocess.run(['latexmk','-pdf','-interaction=nonstopmode',f'comp_S{n}.tex'],capture_output=True)
    res[n]=tot*S/LW
    print(f'S{n}: native {tot:.0f}bp -> width fraction {res[n]:.3f}')
