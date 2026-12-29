// SPDX-License-Identifier: GPL-3.0-only
//! Bounded static directional transfer and deterministic contraction of physical
//! independent sky/polarization Fourier coefficients. No stochastic model here.
use super::{Geometry, Error, Pair, Response, SkyTuple, add,
    validate_frequencies, validate_sky};
use std::mem::size_of;

pub struct FrozenSkyTransfer {
    values: Vec<Response>, // frequency-major, then ordered sky node
    frequency_count: usize,
    sky_count: usize,
}

fn product(a:Pair,b:Pair)->Pair{
    [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]
}

fn read_pair(b:&[u8])->Pair{
    [f64::from_le_bytes(b[..8].try_into().unwrap()),
     f64::from_le_bytes(b[8..16].try_into().unwrap())]
}

impl FrozenSkyTransfer{
    pub fn new(geometry:&Geometry, frequencies:&[f64], sky:&[SkyTuple],
               null_basis:bool,workers:usize,max_transfer_bytes:usize)->Result<Self,Error>{
        validate_frequencies(frequencies)?;
        if frequencies[0]<=0.0{return Err(Error::Frequency);}
        validate_sky(sky)?;
        if workers==0 || workers>32 {return Err(Error::Worker);}
        let count=frequencies.len().checked_mul(sky.len()).ok_or(Error::Budget)?;
        let bytes=count.checked_mul(size_of::<Response>()).ok_or(Error::Budget)?;
        if bytes>max_transfer_bytes{return Err(Error::Budget);}
        let mut values=Vec::new();
        values.try_reserve_exact(count).map_err(|_|Error::Budget)?;
        values.resize(count,[[[0.;2];2];3]);
        let chunk=frequencies.len().div_ceil(workers);
        let capacity=chunk.checked_mul(sky.len()).ok_or(Error::Budget)?;
        std::thread::scope(|scope|{
            let mut handles=Vec::new();
            for (fs,target) in frequencies.chunks(chunk).zip(values.chunks_mut(capacity)){
                handles.push(std::thread::Builder::new().spawn_scoped(scope,move ||{
                    for (&f,row) in fs.iter().zip(target.chunks_exact_mut(sky.len())){
                        for (&(k,u,v,_),transfer) in sky.iter().zip(row){
                            *transfer=geometry.at(f,k,u,v,null_basis)?;
                        }
                    }
                    Ok::<(),Error>(())
                }).map_err(|_|Error::Worker)?);
            }
            for handle in handles{handle.join().map_err(|_|Error::Worker)??;}
            Ok::<(),Error>(())
        })?;
        Ok(Self{values,frequency_count:frequencies.len(),sky_count:sky.len()})
    }

    pub fn transfer_bytes(&self)->usize{self.values.len()*size_of::<Response>()}
    pub fn frequency_count(&self)->usize{self.frequency_count}
    pub fn sky_count(&self)->usize{self.sky_count}

    /// Input little-endian complex128 (frequency, sky, plus/cross). Each input
    /// already has its physical solid-angle/polarization PSD normalization.
    /// No extra weights, FFT factors or factorization of projected CSD.
    /// Numeric budget includes input bytes plus output and one packed copy.
    pub fn project(&self,coefficients:&[u8],workers:usize,max_projection_bytes:usize)
        ->Result<Vec<[Pair;3]>,Error>{
        let row_bytes=self.sky_count.checked_mul(32).ok_or(Error::Budget)?;
        let input_bytes=self.frequency_count.checked_mul(row_bytes).ok_or(Error::Budget)?;
        let output_bytes=self.frequency_count.checked_mul(96).ok_or(Error::Budget)?;
        if coefficients.len()!=input_bytes{return Err(Error::Sky);}
        if input_bytes.checked_add(output_bytes).ok_or(Error::Budget)?>max_projection_bytes{
            return Err(Error::Budget);
        }
        // Each frequency owns an ordered sky sum, independent of workers.
        if workers==0 || workers>32{return Err(Error::Worker);}
        let mut out=Vec::new();
        out.try_reserve_exact(self.frequency_count).map_err(|_|Error::Budget)?;
        out.resize(self.frequency_count,[[0.;2];3]);
        let chunk=self.frequency_count.div_ceil(workers);
        std::thread::scope(|scope|{
            let mut handles=Vec::new();
            for (index,target) in out.chunks_mut(chunk).enumerate(){
                handles.push(std::thread::Builder::new().spawn_scoped(scope,move ||{
                    for (offset,value) in target.iter_mut().enumerate(){
                        let i=index*chunk+offset;
                        let start=i*row_bytes;
                        let input=&coefficients[start..start+row_bytes];
                        let transfer=&self.values[i*self.sky_count..(i+1)*self.sky_count];
                        let mut result=[[0.;2];3];
                        for (node,response) in input.chunks_exact(32).zip(transfer){
                            let z=[read_pair(&node[..16]),read_pair(&node[16..])];
                            if !z.iter().flatten().all(|x|x.is_finite()){return Err(Error::Numerical);}
                            for channel in 0..3{
                                for p in 0..2{
                                    result[channel]=add(result[channel],product(response[channel][p],z[p]));
                                }
                            }
                        }
                        if !result.iter().flatten().all(|x|x.is_finite()){return Err(Error::Numerical);}
                        *value=result;
                    }
                    Ok::<(),Error>(())
                }).map_err(|_|Error::Worker)?);
            }
            for handle in handles{handle.join().map_err(|_|Error::Worker)??;}
            Ok::<(),Error>(())
        })?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn one_direction_and_strict_budgets(){
        let l=gw_constants::ET_TRIANGLE_2020_ARM_M;
        let g=Geometry::new([[[0.,0.,0.],[l,0.,0.],[0.,l,0.]];3]).unwrap();
        let k=[0.,0.,1.];let u=[1.,0.,0.];let v=[0.,1.,0.];
        let sky=[(k,u,v,4.*std::f64::consts::PI)];
        let f=[10.,1000.];
        let transfer=FrozenSkyTransfer::new(&g,&f,&sky,false,2,192).unwrap();
        assert_eq!(transfer.transfer_bytes(),192);
        assert!(FrozenSkyTransfer::new(&g,&f,&sky,false,1,191).is_err());
        let mut b=Vec::new();
        for _ in f { for x in [2.,-3.,0.,0.].iter(){b.extend_from_slice(&f64::to_le_bytes(*x));}}
        let r=transfer.project(&b,2,256).unwrap();
        for (i,&hz) in f.iter().enumerate(){
            let a=g.at(hz,k,u,v,false).unwrap();
            assert_eq!(r[i][0],product(a[0][0],[2.,-3.]));
        }
        assert_eq!(r,transfer.project(&b,1,256).unwrap());
        assert!(transfer.project(&b,1,255).is_err());
        assert!(transfer.project(&b[..b.len()-1],1,256).is_err());
    }
}
