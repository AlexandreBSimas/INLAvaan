"""Restricted XDR R serialization v3 numeric/list decoder; no R evaluation."""
import struct,gzip,hashlib,zipfile,sys,json,csv,io
import numpy as np
class Node:
 def __init__(self,t,v,a=None): self.t=t;self.v=v;self.a=a
 def attrs(self):
  d={}; x=self.a
  while x is not None and x.t!=254:
   assert x.t==2; tag,car,x=x.v; assert tag.t==1; d[tag.v]=car
  return d
 def named(self):
  assert self.t==19; names=self.attrs()['names'].v;return dict(zip([x.v for x in names],self.v))
 def arr(self):
  a=np.asarray(self.v);d=self.attrs().get('dim');return a.reshape(tuple(d.v),order='F') if d else a
class Reader:
 def __init__(self,b):self.b=gzip.decompress(b);self.i=0;self.refs=[]
 def take(self,n):assert 0<=n<=len(self.b)-self.i; x=self.b[self.i:self.i+n];self.i+=n;return x
 def i32(self):return struct.unpack('>i',self.take(4))[0]
 def obj(self):
  f=self.i32(); t=f&255; attr=bool(f&512); tag=bool(f&1024)
  if t==255:
   k=f>>8 or self.i32();return self.refs[k-1]
  if t==254:return Node(t,None)
  if t==1:
   x=Node(t,self.obj().v);self.refs.append(x);return x
  if t==2:
   a=self.obj() if attr else None; tg=self.obj() if tag else None;return Node(t,(tg,self.obj(),self.obj()),a)
  if t==9:
   n=self.i32();return Node(t,None if n==-1 else self.take(n).decode('utf-8'))
  if t in (10,13,14):
   n=self.i32();v=np.frombuffer(self.take(n*(8 if t==14 else 4)),dtype='>f8' if t==14 else '>i4').astype('float64' if t==14 else 'int32')
  elif t in (16,19):v=[self.obj() for _ in range(self.i32())]
  else:raise ValueError(('unsupported type',t,hex(f),self.i))
  return Node(t,v,self.obj() if attr else None)
 def read(self):
  assert self.take(2)==b'X\n';assert self.i32()==3;self.writer=self.i32();self.min_reader=self.i32();assert self.take(self.i32())==b'UTF-8';n=self.obj();assert self.i==len(self.b);return n
if __name__=='__main__':
 with zipfile.ZipFile(sys.argv[1]) as z:
  b=z.read('FIML/controlled-nonlinear.rds');assert hashlib.sha256(b).hexdigest()=='ca466d9ece8991cc78461416ad2bd00c8c4b565b42c174eb34278464421d611d';d=Reader(b).read().named()
  for name,x in d.items():
   print(name)
   for k,v in x.named().items():
    print(' ',k,v.t, list(v.named()) if v.t==19 else v.arr().shape)
    if v.t==19:
     for j,y in v.named().items():print('  ',j,y.t,y.arr().shape if y.t!=19 else list(y.named()),list(y.attrs()))
