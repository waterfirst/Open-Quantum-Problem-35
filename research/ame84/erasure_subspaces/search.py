"""Optimize four orthonormal codewords on selected seven-site graph labels."""
import json
import itertools
from spin_moments import spin_squared

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix

from frames import DIM, INDICES, PARITY, TRIPLES, circulant, erasure_tables, original


def energy_operator(labels, tables):
    """In the label basis, sum P X P† over all nonidentity triple Paulis."""
    n = len(labels)
    lookup = np.full(DIM,-1,dtype=int)
    lookup[labels] = np.arange(n)
    differences = np.bitwise_xor.outer(labels,labels)
    rows, cols, weights = [], [], []
    for delta in np.unique(differences):
        if delta == 0:
            continue
        image = lookup[labels^delta]
        src = np.flatnonzero(image>=0)
        dst = image[src]
        flip = differences[np.ix_(src,src)]
        x = tables[:,delta]
        x = x[x>=0].astype(int)
        signs = (1-2*PARITY[x[:,None,None]&flip]).sum(axis=0)
        cols.extend((src[:,None]*n+src).ravel())
        rows.extend((dst[:,None]*n+dst).ravel())
        weights.extend(signs.ravel())
    k = coo_matrix((weights,(rows,cols)),shape=(n*n,n*n)).tocsr()
    assert (k-k.T).nnz==0
    return k


def frame_and_objective(vector,k):
    z = vector.view(np.complex128).reshape(-1,4)
    q,r = np.linalg.qr(z)
    projector = q @ q.conj().T
    h = (k @ projector.ravel()).reshape(projector.shape)
    loss = np.vdot(projector,h).real/140
    grad_q = h@q / 35
    tangent = grad_q-q@(q.conj().T@grad_q)
    # QR basis changes do not affect the projector. Its horizontal derivative
    # with respect to the input matrix is tangent times R^{-adjoint}.
    grad = np.linalg.solve(r,tangent.conj().T).conj().T
    return q, float(loss), np.ascontiguousarray(grad).ravel().view(np.float64)


def dense_check(q, labels, graph):
    waves = (1-2*PARITY[labels[:,None]&INDICES])*graph/128
    sheets = (q.T @ waves).reshape((4,)+(4,)*7)
    spin_orb = sheets.reshape((2,2)*8).transpose(tuple(range(1,16,2))+tuple(range(0,16,2))).reshape(256,256)/2
    cs = spin_squared() @ spin_orb
    first = float(np.vdot(spin_orb,cs).real)
    second = float(np.vdot(cs,cs).real)
    spin_floor = (first-6)**2/98 + (second-17*first+45)**2/55125
    costs, diagonal, cross, peak = [], [], [], []
    for triple in TRIPLES:
        perm = (0,)+tuple(i+1 for i in triple)+tuple(i+1 for i in range(7) if i not in triple)
        m = sheets.transpose(perm).reshape(4,64,256)
        overlaps = m[:,None] @ m[None,:].conj().swapaxes(-2,-1)
        overlaps[np.arange(4),np.arange(4)] -= np.eye(64)/64
        blocks = np.sum(np.abs(overlaps)**2,axis=(2,3))
        diag = blocks.trace()
        np.fill_diagonal(blocks,0)
        diagonal.append(16*diag)
        cross.append(16*blocks.sum())
        peak.append(blocks.max())
        costs.append(diagonal[-1]+cross[-1])
    target=TRIPLES.index((0,2,5))
    assert spin_floor <= np.mean(costs)+1e-12
    return dict(loss=float(np.mean(costs)),max_cut_penalty=float(max(costs)),
                spin_first=first,spin_second=second,spin_loss_lower_bound=spin_floor,
                target_diagonal=diagonal[target],target_cross=cross[target],
                target_largest_cross_norm_squared=peak[target],
                diagonal_mean=float(np.mean(diagonal)),cross_mean=float(np.mean(cross)),
                max_cross_block_norm_squared=float(max(peak)),
                cut_scores={''.join(str(i+2) for i in t):v for t,v in zip(TRIPLES,costs)})


def graph_signs(rows):
    signs = np.ones(DIM,dtype=np.int32)
    for i,r in enumerate(rows):
        signs *= 1-2*(((INDICES>>i)&1)*PARITY[INDICES&r&((1<<i)-1)])
    return signs


def best_label_plane(hits):
    # Any two distinct minimum-hit labels generate a four-word additive plane.
    pool = np.flatnonzero(hits==hits.min())
    a,b = min(itertools.combinations(pool,2),key=lambda p:hits[p[0]^p[1]])
    return [0,int(a),int(b),int(a^b)]


def run():
    ref_rows,ref_plane,ref = original()
    rng = np.random.default_rng(840704)
    experiments = []
    for name,rows,graph,reference in [('published',ref_rows,ref,ref_plane),
                                     ('circulant_112',circulant((1,1,2)),graph_signs(circulant((1,1,2))),None)]:
        tables = erasure_tables(rows)
        hits = (tables>=0).sum(axis=0)
        base = np.asarray(reference if reference else best_label_plane(hits))
        for n in (8,16,32):
            # Include entire cosets to allow off-diagonal amplitudes with repeated differences.
            # Half the extra cosets favour small overlap with the initial plane.
            labels = list(base)
            for c in range(n//4-1):
                available = np.setdiff1d(INDICES,labels)
                cost = hits[available[:,None]^base].sum(axis=1)
                pool = available[cost==cost.min()] if c%2==0 else available
                new = int(rng.choice(pool))
                labels.extend(base^new)
            labels = np.asarray(labels)
            k = energy_operator(labels,tables)
            init = np.eye(n,4,dtype=complex)
            def fun(x):
                _,loss,grad = frame_and_objective(x,k)
                return loss,grad
            def random_frame():
                return (rng.normal(size=(n,4))+1j*rng.normal(size=(n,4)))/np.sqrt(2*n)
            trial = random_frame()
            start = np.ascontiguousarray(trial).ravel().view(float)
            vec = rng.normal(size=start.size)
            num = (fun(start+1e-6*vec)[0]-fun(start-1e-6*vec)[0])/2e-6
            assert abs(num-fun(start)[1]@vec)<1e-7
            check_0 = dense_check(np.linalg.qr(trial)[0],labels,graph)
            assert abs(check_0['loss']-fun(start)[0]) < 1e-11
            base_loss = fun(init.ravel().view(float))[0]
            records = []
            best, best_q = float('inf'), None
            for restart in range(12):
                width = (0.4,1.,2.5,None)[restart%4]
                z = random_frame()
                if width is not None:
                    z = init + width*z
                x = np.ascontiguousarray(z).ravel().view(float)
                q0, loss0, _ = frame_and_objective(x,k)
                opt = minimize(fun,x,jac=True,method='L-BFGS-B',
                               options={'maxiter':300,'ftol':1e-14,'gtol':1e-9})
                q,loss,_ = frame_and_objective(opt.x,k)
                records.append(dict(initial_loss=loss0,loss=loss,iterations=int(opt.nit),
                                initial_outside_base=float(np.linalg.norm(q0[4:])**2),
                                final_outside_base=float(np.linalg.norm(q[4:])**2)))
                if loss < best:
                    best,best_q=loss,q
            check = dense_check(best_q,labels,graph)
            assert abs(check['loss']-best)<1e-11
            experiments.append(dict(graph=name,labels=labels.tolist(),base_loss=base_loss,
                                    trials=records,independent_best=check))
            if name=='published':
                window = TRIPLES.index((0,2,5))
                one = energy_operator(labels,tables[window:window+1])
                targeted = []
                # Increase the weight on the entire 1247 error, covering each of its
                # 12 off-diagonal blocks as well as the four within-sheet marginals.
                for weight in (4,16,64):
                    target_k = k+(weight-1)*one
                    for index in range(3):
                        z = random_frame()
                        x = np.ascontiguousarray(z).ravel().view(float)
                        def target_fun(a):
                            _, value, grad = frame_and_objective(a,target_k)
                            return value,grad
                        opt = minimize(target_fun,x,method='L-BFGS-B',jac=True,
                                       options={'maxiter':350,'ftol':1e-14,'gtol':1e-9})
                        q,weighted,_ = frame_and_objective(opt.x,target_k)
                        checked = dense_check(q,labels,graph)
                        assert abs(weighted - checked['loss'] -
                                   (weight-1)*checked['cut_scores']['247']/35)<1e-10
                        targeted.append(dict(weight=weight,initial_seed_index=index,
                                             iterations=int(opt.nit),**checked))
                        if checked['loss'] < 3/35-1e-9:
                            np.savez_compressed(f'improved-targeted-{n}-{weight}-{index}.npz',q=q,labels=labels)
                experiments[-1]['targeted']=targeted
            if best < 3/35-1e-9:
                np.savez_compressed(f'improved-{name}-{n}.npz',q=best_q,labels=labels)
    return dict(seed=840704,experiments=experiments)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
