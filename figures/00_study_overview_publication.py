"""Vector Figure 1; numbers/content follow 261105/FIGURE_LEGENDS.md.
Run with matplotlib and numpy. All small data-like drawings are schematics.
Existing draft assets are deliberately preserved.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, PathPatch
from matplotlib.path import Path as MP
import numpy as np

OUT = Path(__file__).resolve().parents[1]/'output'
NAVY='#203B55'; BLUE='#397DA5'; TEAL='#238B85'; GOLD='#B37935'
INK='#202A32'; GRAY='#60717C'; LINE='#CAD4DB'; PALE='#F1F5F7'
plt.rcParams.update({'font.family':'Arial','font.size':7,'svg.fonttype':'none', 'pdf.fonttype':42})
fig=plt.figure(figsize=(180/25.4,158/25.4),facecolor='white')
ax=fig.add_axes([0,0,1,1]); ax.set(xlim=(0,180),ylim=(158,0)); ax.axis('off')
def text(x,y,s,size=7,c=INK,w='normal',ha='left',**kw):
    return ax.text(x,y,s,fontsize=size,color=c,weight=w,ha=ha,va='top',linespacing=1.35,**kw)
def line(x1,y1,x2,y2,c=LINE,lw=.65,**kw): ax.plot([x1,x2],[y1,y2],color=c,lw=lw,**kw)
def rect(x,y,w,h,c=PALE,ec='none',lw=.6):
    ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor=ec,lw=lw))
def arrow(x1,y1,x2,y2,c=GRAY,lw=.8):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=6,lw=lw,color=c,shrinkA=0,shrinkB=0))
def panel(x,y,letter,title,c=NAVY):
    text(x,y,letter.upper(),10,w='bold'); text(x+5,y+.4,title,8,w='bold',c=c)
def person(x,y,c=BLUE,s=1):
    ax.add_patch(Circle((x,y),1.1*s,fc=c,ec='none'))
    ax.add_patch(Rectangle((x-1.1*s,y+1.6*s),2.2*s,3*s,fc=c,ec='none'))
def matrix(x,y,rows,cols,palette,cell=1.4):
    for i in range(rows):
        for j in range(cols): rect(x+j*cell,y+i*cell,cell-.15,cell-.15,palette[(i*7+j*3+i*j)%len(palette)])
def brain(x,y):
    # Smooth anatomical outline with restrained sulcal detail, in local mm.
    v=[(-8,6),(-12,2),(-10,-5),(-5,-5),(-5,-10),(1,-12),(5,-8),(11,-10),(16,-5),(14,0),(18,4),(14,10),(9,11),(8,15),(4,16),(3,12),(-2,13),(-7,11),(-8,6)]
    codes=[MP.MOVETO]+[MP.CURVE4]*18
    ax.add_patch(PathPatch(MP([(x+a,y+b) for a,b in v],codes),fc='#E5EFF4',ec=BLUE,lw=.8))
    for vv in [[(-5,6),(-2,5),(-2,0),(0,-3)],[(1,-6),(3,-3),(1,0),(5,3)],[(7,-4),(5,-1),(8,2),(11,1)],[(0,8),(4,6),(7,8),(11,6)],[(-6,-1),(-3,-2),(-2,-5)]]:
        ax.plot([x+a for a,b in vv],[y+b for a,b in vv],c=BLUE,lw=.6,solid_capstyle='round')
def chrom(x,y,w=40):
    line(x,y,x+w,y,GRAY,.6)
    rect(x+w*.44,y-1,4,2,TEAL)
    for p in [.05,.16,.27,.37,.65,.76,.91]:
        line(x+w*p,y-1.8,x+w*p,y+1.8,BLUE,.8)
    text(x,y+3,'−1 Mb',5.7,c=GRAY); text(x+w,y+3,'+1 Mb',5.7,c=GRAY,ha='right')
    text(x+w*.5,y-5,'5hmC peak',5.8,c=TEAL,ha='center')
def doc(x,y,c):
    rect(x,y,10,12,'white',c)
    for j in range(4): line(x+2,y+2.5+j*2,x+8,y+2.5+j*2,c,.6)

# Reference: biological material and paired molecular data.
panel(5,5,'a','Brain reference')
brain(19,28)
text(35,19,'ROSMAP',8,w='bold',c=NAVY)
text(35,24,'871 participants',7,w='bold')
text(35,29,'Dorsolateral\nprefrontal cortex',6.2,c=GRAY)
text(6,48,'Matched molecular profiles',6.8,w='bold')
matrix(7,55,6,9,['#E7EFF5','#A9C6D8','#6F9FBF','#397DA5'],1.5)
matrix(33,55,6,9,['#E5F2EE','#B4D8CD','#6CB5A5','#238B85'],1.5)
text(13.5,65,'Genotypes',6.2,ha='center',c=BLUE)
text(39.5,65,'Brain 5hmC',6.2,ha='center',c=TEAL)
line(6,71,54,71)
text(6,74,'189,308',11,w='bold',c=NAVY)
text(6,80,'autosomal 5hmC peaks',6.7,c=GRAY)
line(59,6,59,84)
arrow(54,57,64,57)

# Model construction: two genuinely separate analysis paths.
panel(65,5,'b','Genetic prediction and model evaluation')
chrom(70,27,39)
text(89.5,35,'Local genetic predictors',6.2,ha='center',c=GRAY)
arrow(111,27,119,27)
rect(122,17,52,24,'#EDF3F7')
text(125,20,'Elastic net',7.5,w='bold',c=BLUE)
text(125,26,'α = 0.5 · five-fold cross-validation',6.3)
text(125,32,'Individual-level genotype + 5hmC',6.1,c=GRAY)
# Model-selection rail and coefficient glyph.
arrow(148,41,148,47,BLUE)
rect(122,48,52,13,NAVY)
text(148,50,'2,059 predictable peaks',8,c='white',w='bold',ha='center')
text(148,55.7,'CV R² ≥ 0.10',6.4,c='white',ha='center')
rect(66,46,49,27,'#EFF6F4')
text(69,49,'OTTERS',7.5,w='bold',c=TEAL)
text(69,55,'cis-5hmC-QTL summary statistics',6.1)
text(69,60,'P+T · lassosum · SDPR · PRS-CS',6.1)
text(69,65,'Per-peak omnibus test: ACAT-O',6.1,c=GRAY)
arrow(89.5,40,89.5,46,TEAL)
line(115,55,122,55,GRAY,.7,ls=(0,(2,2)))
text(118.5,44,'Benchmark',5.4,c=GRAY,ha='center')
text(122,65,'ROSMAP evaluation',6.6,w='bold',c=NAVY)
text(122,70,'Local SNP heritability vs prediction R²',6.1,c=GRAY)
text(122,74.5,'Observed vs predicted associations',6.1,c=GRAY)
text(122,79,'with 10 AD-related phenotypes',6.1,c=GRAY)

# Clear split: summary weights feed c; individual-level weights feed d/e.
line(5,89,175,89,LINE,.8)
text(5,92,'APPLICATIONS',6.3,w='bold',c=GRAY)
text(175,92,'Association testing without direct 5hmC profiling',6.5,c=NAVY,ha='right')
for x,c in [(5,TEAL),(64,BLUE),(123,GOLD)]: rect(x,100,52,1,c)

panel(5,104,'c','AD discovery',TEAL)
panel(64,104,'d','ADSP evaluation',BLUE)
panel(123,104,'e','Cross-trait transfer',GOLD)
# Input pictograms, aligned across three branches.
doc(7,116,TEAL)
text(20,116,'AD GWAS',7,w='bold')
text(20,121,'ADRD2026 consensus',6.2)
text(20,125,'+ five robustness GWAS',6.2,c=GRAY)
for i in range(3): person(68+i*3.4,117,BLUE,.8)
text(80,116,'Individual-level WGS',6.7,w='bold')
text(80,121,'AD status · CSF pTau',6.2)
text(80,125,'Secondary endpoints',6.2,c=GRAY)
for i in range(3): person(127+i*3.4,117,GOLD,.8)
text(139,116,'UK Biobank',7,w='bold')
text(139,121,'308,884 for BMI',6.3)
text(139,125,'+ seven further phenotypes',5.9,c=GRAY)
for x,c in [(31,TEAL),(90,BLUE),(149,GOLD)]: arrow(x,131,x,135,c)
text(31,137,'OTTERS 5WAS',7,w='bold',ha='center',c=TEAL)
text(90,137,'EN prediction → meta-analysis',6.6,w='bold',ha='center',c=BLUE)
text(149,137,'EN prediction → trait association',6.3,w='bold',ha='center',c=GOLD)
text(31,143,'35 FDR peaks · 15 Bonferroni peaks',6.3,ha='center',c=GRAY)
text(90,143,'3 CSF pTau peaks at FDR < 0.05',6.1,ha='center',c=GRAY)
text(149,143,'50 BMI peaks at Bonferroni significance',6.1,ha='center',c=GRAY)
line(60,104,60,148); line(119,104,119,148)
text(5,153,'5hmC, 5-hydroxymethylcytosine; EN, elastic net; 5WAS, 5hmC-wide association study. Molecular profiles are schematic.',5.6,c=GRAY)
OUT.mkdir(exist_ok=True)
for ext in ['svg','pdf','png']:
    fig.savefig(OUT/f'figure1_overview_publication.{ext}',dpi=600 if ext=='png' else 300,facecolor='white')
plt.close(fig)
print(OUT/'figure1_overview_publication.svg')
