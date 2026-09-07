import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa
from matplotlib.patches import Circle, Polygon, FancyBboxPatch
plt.rcParams.update({
    "font.family":"serif","font.serif":["DejaVu Serif"],"mathtext.fontset":"dejavuserif",
    "font.size":9,"axes.linewidth":0.7,"xtick.direction":"in","ytick.direction":"in",
    "legend.frameon":False,"savefig.bbox":"tight","savefig.pad_inches":0.02})
C={"S":"#1f3b73","T":"#a33b20","G":"#2e7d5b","L":"#7a4fa3","k":"#333333"}
OUT="figs/"
def sym(M): return (M+M.T)/2
def psqrt(A):
    w,V=np.linalg.eigh(sym(A)); w=np.clip(w,0,None); return (V*np.sqrt(w))@V.T
def pinv_sqrt(A):
    w,V=np.linalg.eigh(sym(A)); return (V/np.sqrt(w))@V.T

# ---------------- SPD cone: geodesics inside the Lorentz cone + eigenvalue paths
def fig_spd():
    S=np.array([[3.6,1.1],[1.1,1.0]]); al=np.trace(S)/2; T=al*np.eye(2); Rs=psqrt(S)
    def bw(t):
        P=(1-t)*Rs+t*np.sqrt(al)*np.eye(2); return P@P
    def lin(t): return (1-t)*S+t*T
    def le(t):
        w,V=np.linalg.eigh(S); return (V*np.exp((1-t)*np.log(w)+t*np.log(al)))@V.T
    def ai(t):
        Sh=psqrt(S); Si=pinv_sqrt(S); w,V=np.linalg.eigh(sym(Si@T@Si))
        return sym(Sh@((V*w**t)@V.T)@Sh)
    paths=[("linear",lin,C["k"],"-"),("log-Euclidean",le,C["G"],"--"),
           ("affine-invariant",ai,C["L"],"-."),("Bures--Wasserstein",bw,C["S"],"-")]
    ts=np.linspace(0,1,120)
    fig=plt.figure(figsize=(6.9,2.8))
    ax=fig.add_subplot(1,2,1,projection="3d")
    th=np.linspace(0,2*np.pi,80); rr=np.linspace(0,4.6,30)
    TH,RR=np.meshgrid(th,rr)
    ax.plot_surface(RR*(1+np.cos(TH))/2, RR*(1-np.cos(TH))/2, RR*np.sin(TH)/np.sqrt(2)/1,
                    color="0.85",alpha=0.30,linewidth=0,rstride=2,cstride=4)
    for nm,f,c,st in paths:
        P=np.array([[f(t)[0,0],f(t)[1,1],np.sqrt(2)*f(t)[0,1]] for t in ts])
        ax.plot(P[:,0],P[:,1],P[:,2],st,color=c,lw=1.5,label=nm)
    ax.scatter([S[0,0]],[S[1,1]],[np.sqrt(2)*S[0,1]],s=18,color=C["T"])
    ax.scatter([al],[al],[0],s=18,color=C["T"],marker="s")
    ax.set_xlabel(r"$\Sigma_{11}$",labelpad=-6); ax.set_ylabel(r"$\Sigma_{22}$",labelpad=-6)
    ax.set_zlabel(r"$\sqrt{2}\,\Sigma_{12}$",labelpad=-6)
    ax.tick_params(labelsize=6,pad=-2); ax.view_init(22,-58)
    ax.set_title(r"paths in the cone $\mathbb{S}^2_{++}$",fontsize=8.5,pad=-2)
    ax2=fig.add_subplot(1,2,2)
    for nm,f,c,st in paths:
        E=np.array([np.linalg.eigvalsh(f(t))[::-1] for t in ts])
        ax2.plot(ts,E[:,0],st,color=c,lw=1.4,label=nm)
        ax2.plot(ts,E[:,1],st,color=c,lw=1.4)
    ax2.axhline(al,color="0.6",lw=0.8,ls=":")
    ax2.set_xlabel(r"$t$"); ax2.set_ylabel("eigenvalues")
    ax2.legend(fontsize=7,loc="center right",handlelength=2.0)
    ax2.set_title("eigenvalue trajectories",fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT+"fig_spd_geodesics.pdf"); plt.close(fig)

# ---------------- Bregman / simplex
def fig_bregman():
    fig,axes=plt.subplots(1,2,figsize=(6.6,2.6))
    ax=axes[0]; x=np.linspace(0.05,1.6,400); phi=lambda z: z*np.log(z)-z+1
    ax.plot(x,phi(x),color=C["k"],lw=1.4)
    a,b=0.30,1.40; tang=phi(a)+np.log(a)*(x-a)
    ax.plot(x,tang,"--",color=C["S"],lw=1.0)
    yb=phi(a)+np.log(a)*(b-a)
    ax.plot([b,b],[yb,phi(b)],color=C["T"],lw=1.8)
    ax.scatter([a,b],[phi(a),phi(b)],s=15,color=C["k"],zorder=4)
    ax.text(b+0.04,(phi(b)+yb)/2,r"$D_\phi(\theta\Vert\theta')$",fontsize=8,color=C["T"])
    ax.text(a-0.05,phi(a)-0.22,r"$\theta'$",fontsize=8); ax.text(b-0.03,phi(b)+0.07,r"$\theta$",fontsize=8)
    ax.set_xlabel(r"$\theta$"); ax.set_ylabel(r"$\phi(\theta)$")
    ax.set_title(r"Bregman gap above the tangent",fontsize=8.5)
    ax=axes[1]; V=np.array([[0,0],[1,0],[0.5,np.sqrt(3)/2]])
    ax.add_patch(Polygon(V,closed=True,fill=False,edgecolor=C["k"],lw=1.0))
    ctr=V.mean(0); u=np.ones(3)/3; ts=np.linspace(0,1,80)
    for q in [np.array([0.965,0.025,0.010]),np.array([0.015,0.970,0.015]),
              np.array([0.030,0.060,0.910]),np.array([0.48,0.48,0.04])]:
        P=q@V
        pts=np.array([ (lambda w: (w/w.sum())@V)(q**(1-t)*u**t) for t in ts])
        ax.plot(pts[:,0],pts[:,1],"-",color=C["G"],lw=1.5)
        seg=np.array([(1-t)*P+t*ctr for t in ts])
        ax.plot(seg[:,0],seg[:,1],"--",color=C["S"],lw=1.0)
        ax.scatter([P[0]],[P[1]],s=15,color=C["T"],zorder=4)
    ax.scatter([ctr[0]],[ctr[1]],s=18,marker="s",color=C["k"],zorder=4)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("simplex: e-geodesic (solid) vs\nEuclidean segment (dashed)",fontsize=8.5)
    fig.tight_layout(); fig.savefig(OUT+"fig_bregman.pdf"); plt.close(fig)

# ---------------- generator taxonomy
def fig_taxonomy():
    fig,ax=plt.subplots(figsize=(6.9,3.4)); ax.axis("off")
    ax.set_xlim(0,10); ax.set_ylim(0,5)
    cx,cy=5,2.5
    ax.add_patch(FancyBboxPatch((cx-1.75,cy-0.62),3.5,1.24,boxstyle="round,pad=0.06",
                 fc="#eef2f7",ec=C["S"],lw=1.2))
    ax.text(cx,cy+0.22,r"$\mathbb{E}_\mu[\mathcal{L}h]=0$",ha="center",fontsize=10.5)
    ax.text(cx,cy-0.28,r"$\mathbb{E}_\mu[\Gamma(h,g)]=-\mathbb{E}_\mu[g\,\mathcal{L}h]$",
            ha="center",fontsize=9)
    items=[(r"Euclidean",r"$\Gamma(f)=|\nabla f|^2$"),
           (r"Riemannian $(\mathcal{M},g)$",r"$\Gamma(f)=|\nabla_g f|^2_g$"),
           (r"Fisher--Rao",r"$g=G(\theta)$, Fisher metric"),
           (r"Bregman / Hessian",r"$g=\nabla^2\phi$"),
           (r"RKHS",r"$h\in\mathcal{H}$, unit ball"),
           (r"Wasserstein $W_2$",r"Otto metric, $\mathrm{grad}\,\mathrm{KL}$"),
           (r"Bures--Wasserstein",r"$\mathcal{L}_\Sigma$ Lyapunov"),
           (r"graph $(V,E)$",r"$\Gamma(f)_i=\sum_{j\sim i}w_{ij}(f_j-f_i)^2$"),
           (r"hyperbolic $\mathbb{H}^p$",r"$\kappa=-1$"),
           (r"learned metric",r"$g=g_\varphi(\theta)$")]
    left=[(1.35,4.45),(1.35,3.55),(1.35,2.65),(1.35,1.75),(1.35,0.85)]
    right=[(8.65,4.45),(8.65,3.55),(8.65,2.65),(8.65,1.75),(8.65,0.85)]
    pos=left+right
    for (nm,fo),(x,y),side in zip(items,pos,[-1]*5+[1]*5):
        ha="center"
        ax.text(x,y+0.14,nm,ha=ha,fontsize=8.2)
        ax.text(x,y-0.22,fo,ha=ha,fontsize=7.2,color="0.35")
        x0=cx+side*1.78; y0=cy
        ax.annotate("",xy=(x+(-side)*1.15,y),xytext=(x0,y0),
                    arrowprops=dict(arrowstyle="-",color="0.6",lw=0.8,
                                    connectionstyle="arc3,rad=%.2f"%(0.12*side)))
    fig.savefig(OUT+"fig_taxonomy.pdf"); plt.close(fig)

# ---------------- entropic OT plans
def fig_entropic():
    n=90; x=np.linspace(-3,3,n); y=np.linspace(-3,3,n)
    a=np.exp(-0.5*((x+1.2)/0.55)**2)+0.65*np.exp(-0.5*((x-1.3)/0.45)**2); a/=a.sum()
    b=np.exp(-0.5*((y-0.4)/0.9)**2)+0.5*np.exp(-0.5*((y+1.7)/0.35)**2); b/=b.sum()
    Cst=(x[:,None]-y[None,:])**2
    def sinkhorn(eps,it=3000):
        K=np.exp(-Cst/eps); u=np.ones(n)/n; v=np.ones(n)/n
        for _ in range(it):
            u=a/(K@v+1e-300); v=b/(K.T@u+1e-300)
        return u[:,None]*K*v[None,:]
    fig,axes=plt.subplots(1,4,figsize=(7.0,2.0))
    for ax,eps in zip(axes,[0.005,0.05,0.5,5.0]):
        P=sinkhorn(eps)
        ax.imshow(P**0.45,origin="lower",cmap="Greys",extent=[-3,3,-3,3],aspect="equal")
        ax.set_title(r"$\varepsilon=%g$"%eps,fontsize=8.5)
        ax.set_xticks([-2,0,2]); ax.set_yticks([-2,0,2]); ax.tick_params(labelsize=7)
    axes[0].set_ylabel(r"$y$"); 
    for ax in axes: ax.set_xlabel(r"$x$")
    fig.tight_layout(); fig.savefig(OUT+"fig_entropic.pdf"); plt.close(fig)

# ---------------- sphere geodesic shrinkage
def fig_sphere():
    fig=plt.figure(figsize=(3.3,3.0)); ax=fig.add_subplot(111,projection="3d")
    u=np.linspace(0,2*np.pi,60); v=np.linspace(0,np.pi,40)
    Xs=np.outer(np.cos(u),np.sin(v)); Ys=np.outer(np.sin(u),np.sin(v))
    Zs=np.outer(np.ones_like(u),np.cos(v))
    ax.plot_surface(Xs,Ys,Zs,color="0.9",alpha=0.35,linewidth=0,rstride=3,cstride=3)
    rng=np.random.default_rng(3)
    mu=np.array([0.35,0.25,0.9]); mu/=np.linalg.norm(mu)
    pts=mu+0.42*rng.normal(size=(9,3)); pts/=np.linalg.norm(pts,axis=1,keepdims=True)
    ax.scatter(pts[:,0],pts[:,1],pts[:,2],s=12,color=C["k"])
    xb=pts.mean(0); xb/=np.linalg.norm(xb)
    tgt=np.array([0.0,0.0,1.0])
    om=np.arccos(np.clip(xb@tgt,-1,1)); tt=np.linspace(0,1,80)
    G=np.array([(np.sin((1-t)*om)*xb+np.sin(t*om)*tgt)/np.sin(om) for t in tt])
    ax.plot(G[:,0],G[:,1],G[:,2],color=C["S"],lw=2.0)
    L=np.array([(1-t)*xb+t*tgt for t in tt])
    ax.plot(L[:,0],L[:,1],L[:,2],"--",color=C["T"],lw=1.2)
    ax.scatter([xb[0]],[xb[1]],[xb[2]],s=22,color=C["S"])
    ax.scatter([0],[0],[1],s=22,marker="s",color=C["T"])
    ax.set_box_aspect((1,1,1)); ax.set_axis_off(); ax.view_init(24,35)
    ax.set_title(r"$S^2$: geodesic (solid) and chordal (dashed) shrinkage",fontsize=8)
    fig.savefig(OUT+"fig_sphere.pdf"); plt.close(fig)

# ---------------- graph Stein shrinkage
def fig_graph():
    rng=np.random.default_rng(11); m=26
    pos=rng.uniform(0,1,size=(m,2))
    D=((pos[:,None,:]-pos[None,:,:])**2).sum(-1)
    A=(D<0.085)&(~np.eye(m,dtype=bool))
    theta=np.sin(4*pos[:,0])+np.cos(3*pos[:,1])
    obs=theta+rng.normal(scale=0.55,size=m)
    L=np.diag(A.sum(1))-A.astype(float)
    sh=np.linalg.solve(np.eye(m)+0.55*L,obs)
    fig,axes=plt.subplots(1,3,figsize=(6.9,2.3))
    for ax,val,ttl in zip(axes,[theta,obs,sh],
        [r"signal $\theta$",r"observation $Y$",r"graph shrinkage $(I+cL)^{-1}Y$"]):
        for i in range(m):
            for j in range(i+1,m):
                if A[i,j]: ax.plot(pos[[i,j],0],pos[[i,j],1],color="0.8",lw=0.6,zorder=1)
        s=ax.scatter(pos[:,0],pos[:,1],c=val,cmap="RdBu_r",vmin=-2.2,vmax=2.2,
                     s=42,edgecolors="k",linewidths=0.4,zorder=3)
        ax.set_title(ttl,fontsize=8.5); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
    fig.tight_layout(); fig.savefig(OUT+"fig_graph.pdf"); plt.close(fig)

for f in [fig_spd,fig_bregman,fig_taxonomy,fig_entropic,fig_sphere,fig_graph]:
    f(); print("ok",f.__name__)
