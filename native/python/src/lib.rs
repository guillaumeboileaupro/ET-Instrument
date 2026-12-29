// SPDX-License-Identifier: GPL-3.0-only
use et_instrument_kernels::{self as kernel, Error, Geometry, Pair, Positions, SkyTuple, Vector};
use et_instrument_kernels::frozen_sky::FrozenSkyTransfer;
use pyo3::{exceptions::PyValueError, prelude::*, types::PyBytes};

fn err(e:Error)->PyErr{PyValueError::new_err(format!("ET finite-arm response: {e:?}"))}

fn packed<'py,I:Iterator<Item=Pair>>(py:Python<'py>,size:usize,values:I)->PyResult<Bound<'py,PyBytes>>{
    PyBytes::new_with(py,size,|out|{
        for (dst,value) in out.chunks_exact_mut(16).zip(values){
            dst[..8].copy_from_slice(&value[0].to_le_bytes());
            dst[8..].copy_from_slice(&value[1].to_le_bytes());
        }
        Ok(())
    })
}

#[pyclass(frozen)]
struct NativeGeometry { inner:Geometry }

#[pymethods]
impl NativeGeometry {
    #[new]
    fn new(positions:Positions)->PyResult<Self>{Ok(Self{inner:Geometry::new(positions).map_err(err)?})}

    #[allow(clippy::too_many_arguments)]
    fn directional<'py>(&self,py:Python<'py>,frequencies:Vec<f64>,k:Vector,u:Vector,v:Vector,
                        basis:bool,workers:usize,max_output_bytes:usize)->PyResult<Bound<'py,PyBytes>>{
        let r=py.allow_threads(||kernel::directional(&self.inner,&frequencies,k,u,v,basis,workers,max_output_bytes)).map_err(err)?;
        packed(py,r.len()*96,r.into_iter().flatten().flatten())
    }
    fn isotropic<'py>(&self,py:Python<'py>,frequencies:Vec<f64>,sky:Vec<SkyTuple>,
                      basis:bool,workers:usize,max_output_bytes:usize)->PyResult<Bound<'py,PyBytes>>{
        let r=py.allow_threads(||kernel::isotropic(&self.inner,&frequencies,&sky,basis,workers,max_output_bytes)).map_err(err)?;
        packed(py,r.len()*144,r.into_iter().flatten().flatten())
    }
}

#[pyclass(frozen)]
struct NativeFrozenSkyTransfer { inner:FrozenSkyTransfer }

#[pymethods]
impl NativeFrozenSkyTransfer {
    #[new]
    #[allow(clippy::too_many_arguments)]
    fn new(py:Python<'_>,positions:Positions,frequencies:Vec<f64>,sky:Vec<SkyTuple>,
           null_basis:bool,workers:usize,max_transfer_bytes:usize)->PyResult<Self>{
        let geometry=Geometry::new(positions).map_err(err)?;
        let inner=py.allow_threads(||FrozenSkyTransfer::new(&geometry,&frequencies,&sky,
            null_basis,workers,max_transfer_bytes)).map_err(err)?;
        Ok(Self{inner})
    }
    #[getter]
    fn transfer_bytes(&self)->usize{self.inner.transfer_bytes()}
    fn project<'py>(&self,py:Python<'py>,coefficients:&Bound<'_,PyBytes>,
                    workers:usize,max_projection_bytes:usize)->PyResult<Bound<'py,PyBytes>>{
        let input=coefficients.as_bytes();
        let r=py.allow_threads(||self.inner.project(input,workers,
            max_projection_bytes)).map_err(err)?;
        packed(py,r.len()*48,r.into_iter().flatten())
    }
}

#[pymodule]
fn et_instrument_rust_native(m:&Bound<'_,PyModule>)->PyResult<()>{
    m.add_class::<NativeGeometry>()?;
    m.add_class::<NativeFrozenSkyTransfer>()?;
    Ok(())
}
