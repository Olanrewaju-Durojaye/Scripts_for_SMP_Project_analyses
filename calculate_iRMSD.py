#!/usr/bin/env python3
import argparse, csv, glob, os, sys
import numpy as np
try:
    from Bio.PDB import PDBParser
except ImportError:
    sys.exit("BioPython required: conda install -c conda-forge biopython numpy")

BB=("N","CA","C","O")

def chain(structure,cid):
    m=next(structure.get_models())
    if cid not in m: raise ValueError(f"chain {cid} missing")
    return m[cid]

def residues(c):
    return [r for r in c if r.id[0]==" "]

def rkey(r): return (int(r.id[1]),str(r.id[2]).strip())

def heavy(r):
    return [a for a in r if (a.element or "").upper()!="H" and not a.name.upper().startswith("H")]

def bbmap(c, allowed=None):
    d={}
    for r in residues(c):
        k=rkey(r)
        if allowed is not None and k not in allowed: continue
        for n in BB:
            if n in r: d[(k,n)]=r[n]
    return d

def matched(a,b,allowed=None):
    A,B=bbmap(a,allowed),bbmap(b,allowed)
    keys=sorted(set(A)&set(B))
    if not keys: raise ValueError("no matched backbone atoms")
    return np.array([A[k].coord for k in keys],float),np.array([B[k].coord for k in keys],float),keys

def fit(mob,ref):
    mc,rc=mob.mean(0),ref.mean(0)
    x,y=mob-mc,ref-rc
    u,s,vt=np.linalg.svd(x.T@y)
    R=u@vt
    if np.linalg.det(R)<0:
        u[:,-1]*=-1; R=u@vt
    t=rc-mc@R
    return R,t

def rmsd(a,b): return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))

def iface(rc,pc,cut):
    R,P=residues(rc),residues(pc); rk=set(); pk=set(); c2=cut*cut
    pcache=[(p,np.array([a.coord for a in heavy(p)],float)) for p in P]
    for r in R:
        ra=np.array([a.coord for a in heavy(r)],float)
        if not len(ra): continue
        for p,pa in pcache:
            if not len(pa): continue
            d=ra[:,None,:]-pa[None,:,:]
            if np.any(np.sum(d*d,axis=2)<=c2):
                rk.add(rkey(r)); pk.add(rkey(p))
    return rk,pk

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("-d","--directory",default=".")
    ap.add_argument("--receptor-chain",default="A")
    ap.add_argument("--peptide-chain",default="B")
    ap.add_argument("--cutoff",type=float,default=10.0)
    ap.add_argument("-o","--output",default="iRMSD_results.csv")
    a=ap.parse_args()
    parser=PDBParser(QUIET=True); rows=[]
    print(f"{'System':<10}{'SrtA_RMSD_A':>15}{'Peptide_RMSD_A':>18}{'iRMSD_A':>12}")
    for rp in sorted(glob.glob(os.path.join(a.directory,"*_BoltzGen.pdb"))):
        system=os.path.basename(rp).replace("_BoltzGen.pdb","")
        mp=os.path.join(a.directory,system+"_Boltz2.pdb")
        if not os.path.exists(mp): continue
        rs=parser.get_structure("ref",rp); ms=parser.get_structure("mob",mp)
        rr,mr=chain(rs,a.receptor_chain),chain(ms,a.receptor_chain)
        pp,mpc=chain(rs,a.peptide_chain),chain(ms,a.peptide_chain)
        ref,mob,_=matched(rr,mr); R,t=fit(mob,ref)
        rrms=rmsd(ref,mob@R+t)
        pref,pmob,_=matched(pp,mpc); prms=rmsd(pref,pmob@R+t)
        ri,pi=iface(rr,pp,a.cutoff); mi,mpi=iface(mr,mpc,a.cutoff)
        ur,up=ri|mi,pi|mpi
        parts_ref=[]; parts_mob=[]
        for c1,c2,allowed in [(rr,mr,ur),(pp,mpc,up)]:
            try:
                x,y,_=matched(c1,c2,allowed); parts_ref.append(x); parts_mob.append(y)
            except ValueError: pass
        if parts_ref:
            x=np.vstack(parts_ref); y=np.vstack(parts_mob); ir=rmsd(x,y@R+t); ni=len(x)
        else: ir=float("nan"); ni=0
        rows.append([system,rrms,prms,ir,a.cutoff,len(ref),len(pref),ni,len(ri),len(pi),len(mi),len(mpi)])
        print(f"{system:<10}{rrms:>15.3f}{prms:>18.3f}{ir:>12.3f}")
    out=os.path.join(a.directory,a.output) if not os.path.isabs(a.output) else a.output
    with open(out,"w",newline="") as f:
        w=csv.writer(f); w.writerow(["System","SrtA_backbone_alignment_RMSD_A","Peptide_backbone_RMSD_after_SrtA_alignment_A","Interface_RMSD_A","Interface_cutoff_A","N_SrtA_alignment_atoms","N_peptide_backbone_atoms","N_interface_backbone_atoms","BoltzGen_SrtA_interface_residues","BoltzGen_peptide_interface_residues","Boltz2_SrtA_interface_residues","Boltz2_peptide_interface_residues"]); w.writerows(rows)
    print("\nWritten:",out)

if __name__=="__main__": main()
