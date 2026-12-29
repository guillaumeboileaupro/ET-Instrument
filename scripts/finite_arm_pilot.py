# SPDX-License-Identifier: GPL-3.0-only
"""Historical ideal triangle: native finite-arm response, convergence, resource evidence."""
import json
import resource
import time

import numpy as np
from gw_core.sky import gauss_legendre_sky
from et_instrument.finite_arm import historical_triangle, isotropic_response
from et_instrument.finite_arm_reference import isotropic_reference


def main():
    start=time.perf_counter()
    g=historical_triangle()
    f=np.array([0.,.1,1.,10.,30.,100.,300.,1000.,3000.,10000.])
    coarse=gauss_legendre_sky(24,48,frame_id=g.frame_id)
    fine=gauss_legendre_sky(48,96,frame_id=g.frame_id)
    t=time.perf_counter()
    c=isotropic_response(g,f,coarse,basis="null",workers=1)
    elapsed1=time.perf_counter()-t
    t=time.perf_counter()
    c4=isotropic_response(g,f,coarse,basis="null",workers=4)
    elapsed4=time.perf_counter()-t
    assert np.array_equal(c.values,c4.values)
    r=isotropic_response(g,f,fine,basis="null",workers=4)
    ref=isotropic_reference(g,f,coarse,basis="null",n_path=48)
    scale=np.max(np.abs(r.values),axis=(1,2))
    oracle_error=np.max(np.abs(c.values-ref),axis=(1,2))/scale
    convergence=np.max(np.abs(c.values-r.values),axis=(1,2))/scale
    assert np.max(oracle_error)<1e-12
    assert np.max(convergence)<1e-10
    null_power=r.values[:,2,2].real
    active_power=r.values[:,0,0].real+r.values[:,1,1].real
    print(json.dumps({
        "design_id":g.design_id,"geometry_sha256":g.identity(),
        "frame_id":g.frame_id,"coarse_sky_sha256":coarse.identity(),
        "fine_sky_sha256":fine.identity(),"sky_nodes":[len(coarse.k),len(fine.k)],
        "frequencies_hz":f.tolist(),"max_auto_scaled_path_oracle_error":oracle_error.tolist(),
        "max_auto_scaled_angular_refinement_error":convergence.tolist(),
        "null_to_active_power_ratio":(null_power/active_power).tolist(),
        "null_response_power":null_power.tolist(),"native_1_worker_s":elapsed1,
        "native_4_workers_s":elapsed4,"whole_pilot_s":time.perf_counter()-start,
        "peak_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "output_serialization_budget_bytes":2*len(f)*144,
        "scope":"ideal static bare Michelson; not cavity/site/ET2026a calibration",
    },indent=2))


if __name__=="__main__":
    main()
