"""Reproduce full-factor conditioning experiments; writes a sibling JSON result."""
import numpy as np

def rate(W,H,method='mu'):
 m,r=W.shape;n=H.shape[1];nw=W.size;dim=nw+H.size
 pw=W/(W@H@H.T);ph=H/(W.T@W@H)
 def apply(z):
  A=z[:nw].reshape(W.shape);B=z[nw:].reshape(H.shape)
  E=A@H+W@B
  if method=='mu':
   Anew=A-pw*(E@H.T)
   Bnew=B-ph*(W.T@(Anew@H+W@B))
  else:
   Anew=A-.5*np.linalg.solve(H@H.T,(E@H.T).T).T
   Bnew=B-.5*np.linalg.solve(W.T@W,W.T@E)
  return np.r_[Anew.ravel(),Bnew.ravel()]
 eye=np.eye(dim);J=np.column_stack([apply(z) for z in eye])
 K=np.column_stack([(z[:nw].reshape(W.shape)@H+W@z[nw:].reshape(H.shape)).ravel() for z in eye])
 _,sv,Vt=np.linalg.svd(K,full_matrices=False);V=Vt[sv>sv[0]*1e-10].T
 Jr=V.T@J@V
 vals,vecs=np.linalg.eig(Jr);index=np.argmax(abs(vals));direction=np.real(V@vecs[:,index]);return float(abs(vals[index])),direction,J

def target_cond(W,H):
 s=np.linalg.svd(W@H,compute_uv=False);return s[0]/s[1]


def mu_step(W,H,X):
 W=W*(X@H.T)/(W@H@H.T)
 H=H*(W.T@X)/(W.T@W@H)
 return W,H

def actual(W,H):
 q,direction,J=rate(W,H)
 nw=W.size;A=direction[:nw].reshape(W.shape);B=direction[nw:].reshape(H.shape)
 scale=1e-4/max(np.max(abs(A)/W),np.max(abs(B)/H))
 U=W+scale*A;V=H+scale*B;X=W@H
 initial=np.linalg.norm(U@V-X)
 for t in range(1,50001):
  U,V=mu_step(U,V,X)
  err=np.linalg.norm(U@V-X)/initial
  if err<=.1:break
 # Verify derivative against an independent finite difference of the actual algorithm.
 z=np.r_[A.ravel(),B.ravel()];step=scale*.1
 Up,Vp=mu_step(W+step*A,H+step*B,X)
 fd=(np.r_[Up.ravel(),Vp.ravel()]-np.r_[W.ravel(),H.ravel()])/step
 fd_error=np.linalg.norm(fd-J@z)/np.linalg.norm(z)
 return q,t,err,fd_error

baseW=np.array([[1,.3],[.7,.5],[.3,1],[.5,.8]])
baseH=np.array([[1,.6,.3,.8],[.3,.9,1,.5]])

import json
from pathlib import Path
records=[]
for family,parameters in [('component_amplitude',[1,.1,.01,.001]),('column_similarity',[.5,.2,.1,.03])]:
 for parameter in parameters:
  if family=='component_amplitude':
   W=baseW@np.diag([1,np.sqrt(parameter)]);H=np.diag([1,np.sqrt(parameter)])@baseH
  else:
   d=parameter;W=np.array([[1,1+d],[1+d,1],[1,1+2*d],[1+2*d,1.] ]);H=baseH.copy()
  q,iterations,ratio,derivative_error=actual(W,H)
  records.append(dict(family=family,parameter=parameter,target_condition=target_cond(W,H),
   mu_local_factor=q,scaledgd_local_factor=rate(W,H,'gram')[0],
   mu_sweeps_to_tenth_error=iterations,final_error_ratio=float(ratio),
   derivative_relative_error=float(derivative_error),W=W.tolist(),H=H.tolist()))
# Generic positive perturbations, retaining every reconstruction mode.
rng=np.random.default_rng(123)
random_records=[]
for eps in [1,.01,.001]:
 W=baseW@np.diag([1,np.sqrt(eps)]);H=np.diag([1,np.sqrt(eps)])@baseH;X=W@H
 for seed in range(5):
  U=W*(1+rng.uniform(-1e-3,1e-3,W.shape));V=H*(1+rng.uniform(-1e-3,1e-3,H.shape))
  # Tail ratios estimate the slow mode after fast transients.
  start=None
  for t in range(1501):
   if t==1000:start=np.linalg.norm(U@V-X)
   if t==1500:end=np.linalg.norm(U@V-X);break
   U,V=mu_step(U,V,X)
  random_records.append(dict(amplitude=eps,seed=seed,tail_factor=float((end/start)**(1/500)) if start>1e-13 else None))
# Exact known row support: every row belongs to one component, H may overlap.
support_records=[]
for eps in [1,.01,.0001]:
 for d in [.5,.01,.0001]:
  W=np.array([[1,0],[.7,0],[0,1],[0,.8]])@np.diag([1,eps]);H=np.array([[1,1+d,1,1+2*d],[1+d,1,1+2*d,1.]])
  X=W@H;U=W*rng.uniform(.5,1.5,W.shape);V=rng.uniform(.5,1.5,H.shape)
  U,V=mu_step(U,V,X)
  support_records.append(dict(amplitude=eps,separation=d,target_condition=target_cond(W,H),one_sweep_relative_error=float(np.linalg.norm(U@V-X)/np.linalg.norm(X))))
result=dict(description='Exact rank-two full alternating MU. Local factors are measured on reconstruction-changing directions, with factorization gauge directions removed. ScaledGD uses simultaneous updates and step 0.5. Actual MU trajectories start along the slow linearized mode with maximum relative factor perturbation 1e-4.',dense_families=records,random_initializations=random_records,known_support=support_records)
path=Path(__file__).with_suffix('.json');path.write_text(json.dumps(result,indent=2),encoding='utf-8')
for row in records:print(row['family'],row['target_condition'],row['mu_local_factor'],row['mu_sweeps_to_tenth_error'])
print('Random initializations:',random_records)
print('Saved',path)
