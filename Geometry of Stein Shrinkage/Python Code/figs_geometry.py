"""Conceptual geometry figures for the Stein-geometry survey.
Each figure is written as a standalone PDF. No data are used here; the
figures produced from the Monte Carlo and real-data output are generated
by the two R scripts."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, Circle, Polygon
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 9, "axes.linewidth": 0.7,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "legend.frameon": False, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
C = {"S": "#1f3b73", "T": "#a33b20", "G": "#2e7d5b", "L": "#7a4fa3", "k": "#333333"}
OUT = "figs/"

def sym(M): return (M+M.T)/2
def psqrt(A):
    w,V = np.linalg.eigh(sym(A)); w = np.clip(w,0,None); return (V*np.sqrt(w))@V.T
def pinv_sqrt(A):
    w,V = np.linalg.eigh(sym(A)); return (V/np.sqrt(w))@V.T
def ellipse_pts(A, k=1.0, m=200):
    th = np.linspace(0, 2*np.pi, m); U = np.vstack([np.cos(th), np.sin(th)])
    return (k*psqrt(A)@U)

# ---------------------------------------------------------------- Figure: SPD geodesics
def fig_spd_geodesics():
    S  = np.array([[4.0, 1.6],[1.6, 0.7]])
    al = np.trace(S)/2
    T  = al*np.eye(2)
    ts = np.linspace(0,1,7)
    Rs = psqrt(S)
    def bw(t):  P=(1-t)*Rs+t*np.sqrt(al)*np.eye(2); return P@P
    def lin(t): return (1-t)*S+t*T
    def le(t):
        w,V=np.linalg.eigh(S); return (V*np.exp((1-t)*np.log(w)+t*np.log(al)))@V.T
    def ai(t):
        Sh=psqrt(S); Si=pinv_sqrt(S)
        w,V=np.linalg.eigh(sym(Si@T@Si)); Mt=(V*w**t)@V.T
        return sym(Sh@Mt@Sh)
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 2.05), sharex=True, sharey=True)
    for ax, f, nm in zip(axes, [lin, le, ai, bw],
        ["linear (Euclidean)", "log-Euclidean", "affine-invariant", "Bures--Wasserstein"]):
        for j,t in enumerate(ts):
            E = f(t); P = ellipse_pts(E)
            g = 0.78 - 0.72*j/(len(ts)-1)
            ax.plot(P[0], P[1], lw=1.0 if 0<j<len(ts)-1 else 1.7,
                    color=(g,g,g) if 0<j<len(ts)-1 else (C["S"] if j==0 else C["T"]))
        ax.set_title(nm, fontsize=8.5, pad=4)
        ax.set_aspect("equal"); ax.set_xlim(-3.2,3.2); ax.set_ylim(-3.2,3.2)
        ax.set_xticks([-2,0,2]); ax.set_yticks([-2,0,2])
    axes[0].text(-3.0, 2.6, r"$S$", color=C["S"], fontsize=9)
    axes[0].text(1.9, -2.9, r"$\alpha I$", color=C["T"], fontsize=9)
    fig.savefig(OUT+"fig_spd_geodesics.pdf"); plt.close(fig)

# ---------------------------------------------------------------- Figure: BW shrinkage of a sample ellipse
def fig_bw_shrinkage():
    rng = np.random.default_rng(4)
    Sig = np.array([[2.0,0.9],[0.9,0.6]])
    X = rng.normal(size=(14,2))@psqrt(Sig)
    S = X.T@X/14; al = np.trace(S)/2; R = psqrt(S)
    fig, axes = plt.subplots(1,2, figsize=(6.6,2.7))
    ax = axes[0]
    ax.scatter(X[:,0], X[:,1], s=11, color=C["k"], alpha=.75, zorder=3, linewidths=0)
    for t,st,c,lab in [(0,"-",C["S"],r"$S$"),(0.3,"--",C["G"],r"$\widehat\Sigma_{0.3}$"),
                       (0.6,"-.",C["L"],r"$\widehat\Sigma_{0.6}$"),(1.0,":",C["T"],r"$\alpha I$")]:
        P=(1-t)*R+t*np.sqrt(al)*np.eye(2); E=P@P; Q=ellipse_pts(E,1.5)
        ax.plot(Q[0],Q[1],st,color=c,lw=1.4,label=lab)
    Q=ellipse_pts(Sig,1.5); ax.plot(Q[0],Q[1],"-",color="0.55",lw=1.0,label=r"$\Sigma$")
    ax.set_aspect("equal"); ax.legend(fontsize=7.5,loc="upper left",handlelength=1.6)
    ax.set_title(r"geodesic $t\mapsto\widehat\Sigma_t$, $p=2$, $n=14$", fontsize=8.5)
    ax = axes[1]
    ev = np.linalg.eigvalsh(S)[::-1]; g = np.linspace(0,1,60)
    for i,l in enumerate(ev):
        ax.plot(g, ((1-g)*np.sqrt(l)+g*np.sqrt(al))**2, "-", color=[C["S"],C["G"]][i], lw=1.4,
                label=r"$\lambda_%d(\widehat\Sigma_t)$"%(i+1))
        ax.plot(g, (1-g)*l+g*al, "--", color=[C["S"],C["G"]][i], lw=1.0)
    ax.axhline(al, color=C["T"], ls=":", lw=1.0)
    ax.text(0.02, al*1.05, r"$\alpha=\mathrm{tr}(S)/p$", color=C["T"], fontsize=7.5)
    ax.set_xlabel(r"$t$"); ax.set_ylabel("eigenvalue")
    ax.set_title("solid: geodesic; dashed: linear path", fontsize=8.5)
    ax.legend(fontsize=7.5, loc="upper right", handlelength=1.6)
    fig.tight_layout(); fig.savefig(OUT+"fig_bw_shrinkage.pdf"); plt.close(fig)

# ---------------------------------------------------------------- Figure: OT vs mixture interpolation
def fig_ot_vs_mixture():
    x = np.linspace(-6,10,900)
    def nd(x,m,s): return np.exp(-0.5*((x-m)/s)**2)/(s*np.sqrt(2*np.pi))
    m0,s0,m1,s1 = -2.5,0.6, 6.0,1.4
    ts=[0,0.25,0.5,0.75,1.0]
    fig,axes=plt.subplots(1,2,figsize=(6.6,2.5),sharey=True)
    for j,t in enumerate(ts):
        g=0.80-0.72*j/(len(ts)-1); c=(g,g,g) if 0<j<len(ts)-1 else (C["S"] if j==0 else C["T"])
        axes[0].plot(x,(1-t)*nd(x,m0,s0)+t*nd(x,m1,s1),color=c,lw=1.3)
        axes[1].plot(x,nd(x,(1-t)*m0+t*m1,(1-t)*s0+t*s1),color=c,lw=1.3)
    axes[0].set_title(r"mixture path $(1-t)\mu_0+t\mu_1$",fontsize=8.5)
    axes[1].set_title(r"displacement path in $W_2$",fontsize=8.5)
    for ax in axes: ax.set_xlabel(r"$x$"); ax.set_ylim(0,0.72)
    axes[0].set_ylabel("density")
    fig.tight_layout(); fig.savefig(OUT+"fig_ot_vs_mixture.pdf"); plt.close(fig)

# ---------------------------------------------------------------- Figure: Fisher-Rao half plane
def fig_fisher_rao():
    fig,ax=plt.subplots(figsize=(3.4,2.7))
    def geo(c,r,ax,**kw):
        th=np.linspace(0.02,np.pi-0.02,300); ax.plot(c+r*np.cos(th), r*np.sin(th)/np.sqrt(2), **kw)
    for c,r in [(0,1.4),(0.6,2.4),(-0.8,2.0)]:
        geo(c,r,ax,color="0.6",lw=0.8)
    geo(-0.2,1.9,ax,color=C["S"],lw=1.6)
    ax.plot([-0.2-1.9],[0],marker="",)
    pts={r"$(\mu_1,\sigma_1)$":(-1.35,0.92),r"$(\mu_2,\sigma_2)$":(1.05,1.05)}
    ax.scatter([-1.35,1.05],[0.92,1.05],s=16,color=C["T"],zorder=4)
    ax.text(-2.35,1.02,r"$(\mu_1,\sigma_1)$",fontsize=8,color=C["T"])
    ax.text(1.15,1.05,r"$(\mu_2,\sigma_2)$",fontsize=8,color=C["T"])
    ax.axhline(0,color="k",lw=0.8)
    ax.set_xlim(-3.2,3.2); ax.set_ylim(-0.08,1.9)
    ax.set_xlabel(r"$\mu$"); ax.set_ylabel(r"$\sigma$")
    ax.set_title(r"Fisher--Rao geodesics for $N(\mu,\sigma^2)$",fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT+"fig_fisher_rao.pdf"); plt.close(fig)

# ---------------------------------------------------------------- Figure: Bregman geometry
def fig_bregman():
    fig,axes=plt.subplots(1,2,figsize=(6.6,2.5))
    ax=axes[0]
    x=np.linspace(0.05,1.55,400); phi=lambda z: z*np.log(z)-z+1
    ax.plot(x,phi(x),color=C["k"],lw=1.3)
    a=0.35; b=1.25
    tang=phi(a)+np.log(a)*(x-a)
    ax.plot(x,tang,"--",color=C["S"],lw=1.0)
    ax.plot([b,b],[tang[np.argmin(abs(x-b))],phi(b)],color=C["T"],lw=1.6)
    ax.scatter([a,b],[phi(a),phi(b)],s=14,color=C["k"],zorder=4)
    ax.text(b+0.03,(phi(b)+tang[np.argmin(abs(x-b))])/2,r"$D_\phi(\theta\Vert\theta')$",
            fontsize=8,color=C["T"])
    ax.text(a-0.02,phi(a)-0.16,r"$\theta'$",fontsize=8); ax.text(b-0.02,phi(b)+0.05,r"$\theta$",fontsize=8)
    ax.set_xlabel(r"$\theta$"); ax.set_title(r"$D_\phi$ as the gap above the tangent",fontsize=8.5)
    ax=axes[1]
    V=np.array([[0,0],[1,0],[0.5,np.sqrt(3)/2]])
    ax.add_patch(Polygon(V,closed=True,fill=False,edgecolor=C["k"],lw=1.0))
    ctr=V.mean(0)
    rng=np.random.default_rng(1)
    for q in [np.array([0.86,0.09,0.05]),np.array([0.06,0.88,0.06]),np.array([0.10,0.15,0.75])]:
        P=q@V
        ts=np.linspace(0,1,40)
        pts=np.array([ (lambda w: (w/w.sum())@V)(q**(1-t)*(np.ones(3)/3)**t) for t in ts])
        ax.plot(pts[:,0],pts[:,1],color=C["G"],lw=1.2)
        seg=np.array([(1-t)*P+t*ctr for t in ts])
        ax.plot(seg[:,0],seg[:,1],"--",color=C["S"],lw=0.9)
        ax.scatter([P[0]],[P[1]],s=14,color=C["T"],zorder=4)
    ax.scatter([ctr[0]],[ctr[1]],s=16,marker="s",color=C["k"],zorder=4)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("simplex: KL (solid) vs Euclidean (dashed)",fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT+"fig_bregman.pdf"); plt.close(fig)

# ---------------------------------------------------------------- Figure: Poincare disk
def fig_poincare():
    fig,ax=plt.subplots(figsize=(3.2,3.2))
    ax.add_patch(Circle((0,0),1,fill=False,color=C["k"],lw=1.1))
    def hgeo(a,b,ax,**kw):
        # geodesic through a,b in Poincare disk: circle orthogonal to boundary
        def inv(z): return z/ (abs(z)**2)
        A,B=complex(*a),complex(*b)
        if abs(A.real*B.imag-A.imag*B.real)<1e-9:
            ax.plot([a[0],b[0]],[a[1],b[1]],**kw); return
        Ai=inv(A)
        M=np.array([[A.real,A.imag,1],[B.real,B.imag,1],[Ai.real,Ai.imag,1]])
        rhs=-np.array([abs(A)**2,abs(B)**2,abs(Ai)**2])
        try: D,E,F=np.linalg.solve(M,rhs)
        except np.linalg.LinAlgError:
            ax.plot([a[0],b[0]],[a[1],b[1]],**kw); return
        c=np.array([-D/2,-E/2]); r=np.sqrt(max(c@c-F,1e-9))
        t0=np.arctan2(a[1]-c[1],a[0]-c[0]); t1=np.arctan2(b[1]-c[1],b[0]-c[0])
        if t1-t0>np.pi: t1-=2*np.pi
        if t0-t1>np.pi: t0-=2*np.pi
        th=np.linspace(t0,t1,200); ax.plot(c[0]+r*np.cos(th),c[1]+r*np.sin(th),**kw)
    rng=np.random.default_rng(7)
    root=np.array([0.0,0.0]); lvl1=[]
    for k in range(3):
        a=2*np.pi*k/3+0.4; lvl1.append(0.55*np.array([np.cos(a),np.sin(a)]))
    for P in lvl1:
        hgeo(root,P,ax,color="0.55",lw=0.9)
        for j in range(3):
            ang=np.arctan2(P[1],P[0])+(j-1)*0.42
            Q=0.90*np.array([np.cos(ang),np.sin(ang)])
            hgeo(P,Q,ax,color="0.72",lw=0.7)
            ax.scatter([Q[0]],[Q[1]],s=7,color=C["k"],zorder=4)
        ax.scatter([P[0]],[P[1]],s=14,color=C["k"],zorder=4)
    ax.scatter([0],[0],s=22,marker="s",color=C["T"],zorder=5)
    Xp=0.90*np.array([np.cos(0.4+0.42),np.sin(0.4+0.42)])
    hgeo(Xp,root,ax,color=C["S"],lw=1.7)
    ax.annotate("", xy=(0.42*Xp[0],0.42*Xp[1]), xytext=(Xp[0],Xp[1]),
                arrowprops=dict(arrowstyle="-|>",color=C["S"],lw=1.2,shrinkA=0,shrinkB=0))
    ax.text(-0.16,-0.20,r"root",fontsize=8,color=C["T"])
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.08,1.08); ax.set_ylim(-1.08,1.08)
    ax.set_title(r"shrinkage along a geodesic in $\mathbb{H}^2$",fontsize=8.5)
    fig.savefig(OUT+"fig_poincare.pdf"); plt.close(fig)

for f in [fig_spd_geodesics, fig_bw_shrinkage, fig_ot_vs_mixture, fig_fisher_rao,
          fig_bregman, fig_poincare]:
    f(); print("ok", f.__name__)
