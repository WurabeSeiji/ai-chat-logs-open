# 点検用の軽い確認（N=64, 1000 歩 x 3 本）。丸めの入り方だけを変えた Case 2 が τ=1000 でどの状態にいるか。
import numpy as np, sys, time, math, warnings
warnings.filterwarnings("ignore")
D="/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127/"
sys.path.insert(0,D)
from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_D1_case2_thawed_relational_axes_v0 import extract_covariant_operators, build_frame_from_sym8
O8=np.array(make_mult_table(8),dtype=np.float64)
c=np.load(D+"results/tri_loop_n64_tau10000_case2_control_states.npz")
U0=c["U_tau0"]
def readout(U):
    Un=U/np.linalg.norm(U); P=tri_prod_fast(Un); nrm=float(np.linalg.norm(P))
    U6=Un.reshape(8,8,8,8,8,8).transpose(0,2,4,1,3,5).reshape(512,512); sv=np.linalg.svd(U6,compute_uv=False)[:4]
    ops=extract_covariant_operators(Un,O8); fg=build_frame_from_sym8(O8,ops["G_out"])
    d1=proj_dist(Un,P/nrm)
    V6=(Un**2).reshape(8,8,8,8,8,8); eA=(V6.sum(axis=(1,2,3,4,5))+V6.sum(axis=(0,1,3,4,5))+V6.sum(axis=(0,1,2,3,5)))/3
    return f"||P||={nrm:.6f} d1={d1:.3f} sv=({','.join('%.4f'%s for s in sv)}) nz={(np.abs(Un)>1e-5).sum()} x2/im={fg['x2_over_im']:.5f} e3v3^2={fg['e3_v3_align']:.4f} W2={fg['W2_frac']:.5f} top3axes={sorted(np.argsort(-eA)[:3].tolist())} E_ani={ops['E_aniso_in']:.2e}"
out={}
for name,mode in [("A_div","div"),("B_mul","mul"),("C_pow2","pow2")]:
    U=U0.copy(); t0=time.time()
    for tau in range(1,1001):
        P=tri_prod_fast(U)
        if mode=="div": U=P/float(np.linalg.norm(P))
        elif mode=="mul": U=P*(1.0/float(np.linalg.norm(P)))
        else: U=np.ldexp(P,-math.frexp(float(np.abs(P).max()))[1])
        if tau in (100,150,220,500,1000): print(name,"tau=%4d"%tau,readout(U),flush=True)
    out[name]=U/np.linalg.norm(U); print("   %.1fs"%(time.time()-t0))
print("A vs saved tau1000 bit-equal:",np.array_equal(out["A_div"],c["U_tau1000"]))
np.savez_compressed("07_速報K_Case2丸め違い1000歩_claude_v0_states.npz",**out)
