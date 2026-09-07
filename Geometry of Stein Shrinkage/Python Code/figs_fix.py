import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({"font.family":"serif","font.serif":["DejaVu Serif"],
 "mathtext.fontset":"dejavuserif","font.size":9,"axes.linewidth":0.7,
 "xtick.direction":"in","ytick.direction":"in","legend.frameon":False,
 "savefig.bbox":"tight","savefig.pad_inches":0.02})
C={"S":"#1f3b73","T":"#a33b20","G":"#2e7d5b","L":"#7a4fa3","k":"#333333"}
OUT="figs/"
def sym(M): return (M+M.T)/2
def psqrt(A):
    w,V=np.linalg.eigh(sym(A)); w=np.clip(w,0,None); return (V*np.sqrt(w))@V.T
def pinv_sqrt(A):
    w,V=np.linalg.eigh(sym(A)); return (V/np.sqrt(w))@V.T

def fig_spd():
    S=np.array([[3.6,1.15],[1.15,1.0]]); al=np.trace(S)/2; Rs=psqrt(S)
    th=np.pi/3.0; Q=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    S0=Q@np.diag([0.55,3.2])@Q.T          # non-commuting target of the same trace scale
    def paths_to(target):
        R0=psqrt(target)
        def f_bw(t):
            U=np.linalg.svd(R0@Rs); U=U[0]@U[2]
            P=(1-t)*Rs+t*(R0@U); return sym(P@P.T)
        f_lin=lambda t:(1-t)*S+t*target
        def f_le(t):
            w,V=np.linalg.eigh(S); LS=(V*np.log(w))@V.T
            w0,V0=np.linalg.eigh(sym(target)); L0=(V0*np.log(w0))@V0.T
            w1,V1=np.linalg.eigh(sym((1-t)*LS+t*L0)); return (V1*np.exp(w1))@V1.T
        def f_ai(t):
            Sh=psqrt(S); Si=pinv_sqrt(S); w,V=np.linalg.eigh(sym(Si@target@Si))
            return sym(Sh@((V*w**t)@V.T)@Sh)
        return [("linear",f_lin,C["k"],"-"),("log-Euclidean",f_le,C["G"],(0,(5,2))),
                ("affine-invariant",f_ai,C["L"],(0,(1,1.4))),("Bures--Wasserstein",f_bw,C["S"],"-")]
    ts=np.linspace(0,1,300)
    def shape(M):
        tr=np.trace(M); return np.array([(M[0,0]-M[1,1])/tr, 2*M[0,1]/tr])
    fig,axes=plt.subplots(1,2,figsize=(6.9,2.95))
    ax=axes[0]; ax.add_patch(Circle((0,0),1,fill=False,color="0.45",lw=1.0))
    for nm,f,c,st in paths_to(S0):
        P=np.array([shape(f(t)) for t in ts])
        ax.plot(P[:,0],P[:,1],ls=st,color=c,lw=1.7 if nm.startswith("Bures") else 1.2,label=nm)
    z=shape(S); z0=shape(S0)
    ax.scatter([z[0],z0[0]],[z[1],z0[1]],s=22,color=C["T"],zorder=5)
    ax.text(z[0]+0.05,z[1]-0.02,r"$S$",fontsize=9,color=C["T"])
    ax.text(z0[0]-0.22,z0[1]+0.05,r"$\Sigma_0$",fontsize=9,color=C["T"])
    ax.set_aspect("equal"); ax.set_xlim(-1.12,1.12); ax.set_ylim(-1.12,1.12)
    ax.set_xticks([-1,0,1]); ax.set_yticks([-1,0,1])
    ax.set_xlabel(r"$(\Sigma_{11}-\Sigma_{22})/\mathrm{tr}\,\Sigma$")
    ax.set_ylabel(r"$2\Sigma_{12}/\mathrm{tr}\,\Sigma$")
    ax.set_title("non-commuting endpoints: shape coordinates",fontsize=8.5)
    ax.legend(fontsize=6.8,loc="lower left",handlelength=2.2)
    ax2=axes[1]
    for nm,f,c,st in paths_to(al*np.eye(2)):
        E=np.array([np.linalg.eigvalsh(f(t))[::-1] for t in ts])
        ax2.plot(ts,E[:,0],ls=st,color=c,lw=1.6 if nm.startswith("Bures") else 1.2,label=nm)
        ax2.plot(ts,E[:,1],ls=st,color=c,lw=1.6 if nm.startswith("Bures") else 1.2)
    ax2.axhline(al,color="0.6",lw=0.8,ls=":")
    ax2.set_xlabel(r"$t$"); ax2.set_ylabel("eigenvalues"); ax2.set_ylim(0.2,4.35)
    ax2.set_title(r"isotropic target $\alpha I$: eigenvalue paths",fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT+"fig_spd_geodesics.pdf"); plt.close(fig)

def fig_sphere():
    fig=plt.figure(figsize=(3.4,3.0)); ax=fig.add_subplot(111,projection="3d")
    u=np.linspace(0,2*np.pi,120); v=np.linspace(0,np.pi,60)
    for vv in np.linspace(0.15,np.pi-0.15,9):
        ax.plot(np.cos(u)*np.sin(vv),np.sin(u)*np.sin(vv),np.cos(vv)*np.ones_like(u),
                color="0.87",lw=0.5)
    for uu in np.linspace(0,2*np.pi,13):
        ax.plot(np.cos(uu)*np.sin(v),np.sin(uu)*np.sin(v),np.cos(v),color="0.87",lw=0.5)
    rng=np.random.default_rng(5)
    mu=np.array([0.75,0.45,0.5]); mu/=np.linalg.norm(mu)
    pts=mu+0.30*rng.normal(size=(11,3)); pts/=np.linalg.norm(pts,axis=1,keepdims=True)
    vis=pts[:,0]+pts[:,1]>-0.2
    ax.scatter(pts[vis,0],pts[vis,1],pts[vis,2],s=13,color=C["k"],depthshade=False)
    xb=pts.mean(0); xb/=np.linalg.norm(xb)
    tgt=np.array([0.05,-0.55,0.83]); tgt/=np.linalg.norm(tgt)
    om=np.arccos(np.clip(xb@tgt,-1,1)); tt=np.linspace(0,1,120)
    G=np.array([(np.sin((1-t)*om)*xb+np.sin(t*om)*tgt)/np.sin(om) for t in tt])
    Ln=np.array([(1-t)*xb+t*tgt for t in tt])
    ax.plot(G[:,0],G[:,1],G[:,2],color=C["S"],lw=2.2)
    ax.plot(Ln[:,0],Ln[:,1],Ln[:,2],"--",color=C["T"],lw=1.3)
    ax.scatter([xb[0]],[xb[1]],[xb[2]],s=26,color=C["S"],depthshade=False)
    ax.scatter([tgt[0]],[tgt[1]],[tgt[2]],s=26,marker="s",color=C["T"],depthshade=False)
    ax.text(xb[0]+.06,xb[1]+.05,xb[2]+.10,r"$\bar\theta$",fontsize=9,color=C["S"])
    ax.text(tgt[0]-.02,tgt[1]-.30,tgt[2]+.05,r"$\theta_0$",fontsize=9,color=C["T"])
    ax.set_box_aspect((1,1,1)); ax.set_axis_off(); ax.view_init(26,-58)
    ax.set_title("geodesic (solid) and chordal (dashed)\nshrinkage on $S^{2}$",fontsize=8.5)
    fig.savefig(OUT+"fig_sphere.pdf"); plt.close(fig)

fig_spd(); fig_sphere(); print("ok")
