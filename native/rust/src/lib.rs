// SPDX-License-Identifier: GPL-3.0-only
//! Static, ideal bare-Michelson finite-arm response. No optical cavity model.
use gw_constants::C_M_S;
use std::f64::consts::PI;
use std::mem::size_of;

pub type Vector = [f64; 3];
pub type Positions = [[Vector; 3]; 3]; // per channel: vertex, positive and negative arm endpoints
pub type Pair = [f64; 2];
pub type Response = [[Pair; 2]; 3];
pub type Matrix = [[Pair; 3]; 3];
pub type SkyTuple = (Vector, Vector, Vector, f64);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error { Geometry, Sky, Frequency, Budget, Numerical, Worker }

#[derive(Clone, Copy)]
struct Arm { direction: Vector, light_time: f64 }

pub struct Geometry {
    vertices: [Vector; 3],
    arms: [[Arm; 2]; 3],
}

fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(x,y)| x*y).sum()
}
fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i|a[i]-b[i])
}
fn cross(a: Vector, b: Vector) -> Vector {
    [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
}
fn norm(a: Vector) -> f64 { a[0].hypot(a[1]).hypot(a[2]) }
fn finite(a: Vector) -> bool { a.iter().all(|v|v.is_finite()) }

impl Geometry {
    pub fn new(positions: Positions) -> Result<Self,Error> {
        fn arm(a:Vector,b:Vector)->Result<Arm,Error>{
            let v=sub(b,a);
            let l=norm(v);
            if !l.is_finite() || l<=0.0 {return Err(Error::Geometry);}
            Ok(Arm{direction:v.map(|x|x/l),light_time:l/C_M_S})
        }
        let mut arms=Vec::with_capacity(3);
        for p in positions {
            if !p.iter().all(|&x|finite(x)) {return Err(Error::Geometry);}
            let a=arm(p[0],p[1])?;
            let b=arm(p[0],p[2])?;
            if norm(cross(a.direction,b.direction))<=1e-12
                || a.light_time<=0.0 || b.light_time<=0.0 {
                return Err(Error::Geometry);
            }
            arms.push([a,b]);
        }
        Ok(Self{vertices:positions.map(|p|p[0]),arms:arms.try_into().map_err(|_|Error::Geometry)?})
    }

    fn at(&self,f:f64,k:Vector,u:Vector,v:Vector,basis:bool)->Result<Response,Error>{
        let omega=2.0*PI*f;
        let mut response=[[[0.0;2];2];3];
        for (i,r) in response.iter_mut().enumerate() {
            let origin=dot(k,self.vertices[i])/C_M_S;
            for (j,a) in self.arms[i].iter().enumerate(){
                let mu=dot(k,a.direction).clamp(-1.0,1.0);
                let x=omega*a.light_time;
                let half_out=0.5*x*(1.0-mu);
                let half_in=0.5*x*(1.0+mu);
                let outbound=phase(-omega*origin-0.5*x*(3.0+mu));
                let inbound=phase(-omega*origin-half_in);
                let transfer=add(scale(outbound,0.5*sinc(half_out)),scale(inbound,0.5*sinc(half_in)));
                let p=dot(a.direction,u);
                let q=dot(a.direction,v);
                let sign=if j==0 {0.5} else {-0.5};
                r[0]=add(r[0],scale(transfer,sign*(p*p-q*q)));
                r[1]=add(r[1],scale(transfer,sign*2.0*p*q));
            }
        }
        if basis {
            // Form the null amplitude before squaring; never subtract nearly equal PSDs.
            let [a,b,c]=response;
            response=std::array::from_fn(|i|std::array::from_fn(|p|match i{
                0=>scale(add(a[p],scale(b[p],-1.0)),1.0/2.0_f64.sqrt()),
                1=>scale(add(add(a[p],b[p]),scale(c[p],-2.0)),1.0/6.0_f64.sqrt()),
                _=>scale(add(add(a[p],b[p]),c[p]),1.0/3.0_f64.sqrt())
            }));
        }
        if response.iter().flatten().flatten().all(|x|x.is_finite()) {Ok(response)}
        else {Err(Error::Numerical)}
    }
}

fn sinc(x:f64)->f64 { if x==0.0 {1.0} else {x.sin()/x} }
fn phase(x:f64)->Pair {let (s,c)=x.sin_cos();[c,s]}
fn add(a:Pair,b:Pair)->Pair{[a[0]+b[0],a[1]+b[1]]}
fn scale(a:Pair,x:f64)->Pair{[a[0]*x,a[1]*x]}
fn outer(a:Pair,b:Pair)->Pair {[a[0]*b[0]+a[1]*b[1],a[1]*b[0]-a[0]*b[1]]}

fn validate_frame(k:Vector,u:Vector,v:Vector)->Result<(),Error>{
    let tol=1e-12;
    if ![k,u,v].iter().all(|&a|finite(a)&&(norm(a)-1.0).abs()<=tol)
        || dot(k,u).abs()>tol || dot(k,v).abs()>tol || dot(u,v).abs()>tol
        || norm(sub(cross(u,v),k))>2.0*tol {Err(Error::Sky)} else {Ok(())}
}
fn validate_frequencies(f:&[f64])->Result<(),Error>{
    if f.is_empty() || f.iter().any(|&v|!v.is_finite()||v<0.0)
        || f.windows(2).any(|p|p[1]<=p[0]) {Err(Error::Frequency)} else {Ok(())}
}

// Each output frequency owns its complete ordered sky reduction. No F*sky transfer
// tensor, no nondeterministic parallel reductions. Bound numeric output plus one
// equal-size serialization buffer, excluding caller arrays and thread stacks.
fn frequency_map<T: Copy+Default+Send, F: Fn(f64)->Result<T,Error>+Sync>(
    f:&[f64], workers:usize, max_output_bytes:usize, eval:F
)->Result<Vec<T>,Error>{
    validate_frequencies(f)?;
    if workers==0 || workers>32 {return Err(Error::Worker);}
    let bytes=f.len().checked_mul(size_of::<T>()).and_then(|n|n.checked_mul(2)).ok_or(Error::Budget)?;
    if bytes>max_output_bytes{return Err(Error::Budget);}
    let mut out=Vec::new();
    out.try_reserve_exact(f.len()).map_err(|_|Error::Budget)?;
    out.resize(f.len(),T::default());
    let chunk=f.len().div_ceil(workers);
    std::thread::scope(|s|{
        let mut handles=Vec::new();
        for (target,fs) in out.chunks_mut(chunk).zip(f.chunks(chunk)){
            let eval=&eval;
            handles.push(s.spawn(move ||->Result<(),Error>{
                for (value,&hz) in target.iter_mut().zip(fs){*value=eval(hz)?;}
                Ok(())
            }));
        }
        for handle in handles { handle.join().map_err(|_|Error::Worker)??; }
        Ok::<(),Error>(())
    })?;
    Ok(out)
}

pub fn directional(geometry:&Geometry, f:&[f64], k:Vector,u:Vector,v:Vector,
                   basis:bool,workers:usize,max_output_bytes:usize)->Result<Vec<Response>,Error>{
    validate_frame(k,u,v)?;
    frequency_map(f,workers,max_output_bytes,|hz|geometry.at(hz,k,u,v,basis))
}

fn validate_sky(sky:&[SkyTuple])->Result<(),Error>{
    if sky.is_empty() || sky.len()>1_000_000{return Err(Error::Sky);}
    let mut weights=0.0;
    for &(k,u,v,w) in sky {
        validate_frame(k,u,v)?;
        if !w.is_finite() || w<=0.0{return Err(Error::Sky);}
        weights+=w;
    }
    // Shared quadrature contract uses a 1e-12 absolute normalization tolerance.
    // Allow ordered scalar summation roundoff across a bounded number of nodes.
    if (weights-4.0*PI).abs()>1e-12+8.0*f64::EPSILON*sky.len() as f64*4.0*PI{
        return Err(Error::Sky);
    }
    Ok(())
}

pub fn isotropic(geometry:&Geometry, f:&[f64], sky:&[SkyTuple],
                 basis:bool,workers:usize,max_output_bytes:usize)->Result<Vec<Matrix>,Error>{
    validate_sky(sky)?;
    frequency_map(f,workers,max_output_bytes,|hz|{
        let mut c=[[[0.0;2];3];3];
        for &(k,u,v,w) in sky {
            let r=geometry.at(hz,k,u,v,basis)?;
            let fraction=w/(8.0*PI);
            for i in 0..3 {
                for j in i..3{
                    for p in 0..2{c[i][j]=add(c[i][j],scale(outer(r[i][p],r[j][p]),fraction));}
                }
            }
        }
        for i in 0..3 {
            c[i][i][1]=0.0;
            for j in i+1..3 { c[j][i]=[c[i][j][0],-c[i][j][1]]; }
        }
        if c.iter().flatten().flatten().all(|x|x.is_finite()){Ok(c)}else{Err(Error::Numerical)}
    })
}

pub mod frozen_sky;

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn normal_incidence_orthogonal_arms(){
        let l=gw_constants::ET_TRIANGLE_2020_ARM_M;
        let g=Geometry::new([[[0.,0.,0.],[l,0.,0.],[0.,l,0.]];3]).unwrap();
        let k=[0.,0.,1.];let u=[1.,0.,0.];let v=[0.,1.,0.];
        let f=[0.,1000.];
        let r=directional(&g,&f,k,u,v,false,2,10000).unwrap();
        assert_eq!(r[0][0],[[1.,0.],[0.,0.]]);
        let x=2.*PI*f[1]*l/C_M_S;
        let expected=scale(phase(-x),sinc(x));
        assert!(norm([r[1][0][0][0]-expected[0],r[1][0][0][1]-expected[1],0.])<1e-15);
        assert!(directional(&g,&f,k,u,v,false,1,1).is_err());
    }
}
