// Run node verify_routing.mjs. No external packages or generated data.
import assert from 'node:assert/strict'
const vec=(n,f=i=>i)=>Array.from({length:n},(_,i)=>f(i))
let state=712895
function shuffle(v){
  for(let i=v.length-1;i>0;i--){
    state=(Math.imul(1664525,state)+1013904223)>>>0
    const j=state%(i+1)
    ;[v[i],v[j]]=[v[j],v[i]]
  }
  return v
}
function exchange(a,i,j){[a[i],a[j]]=[a[j],a[i]]}
function* perms(a){
  if(!a.length){yield [];return}
  for(let i=0;i<a.length;i++)
    for(const b of perms(a.filter((_,j)=>i!==j))) yield [a[i],...b]
}
// Cartesian route, with a permutation represented by the final token positions.
function schedule(to,radices){
  const n=to.length
  if(radices.length===1) return [to]
  const d=radices[0], m=n/d
  const A=vec(n), B=vec(n), C=vec(n)
  color(d,m,vec(n),i=>Math.floor(i/d),i=>Math.floor(to[i]/d),(i,k)=>{
    const x=Math.floor(i/d)*d+k, y=Math.floor(to[i]/d)*d+k
    A[i]=x; B[x]=y; C[y]=to[i]
  })
  const middle=vec(2*radices.length-3,()=>vec(n))
  for(let k=0;k<d;k++){
    const sub=schedule(vec(m,i=>Math.floor(B[d*i+k]/d)),radices.slice(1))
    for(const [j,stage] of sub.entries()) for(let i=0;i<m;i++) middle[j][i*d+k]=stage[i]*d+k
  }
  return [A,...middle,C]
}
function color(degree,n,list,src,dst,put){
  const adj=vec(n,()=>new Set())
  for(const i of list) adj[src(i)].add(i)
  for(let k=0;k<degree;k++){
    const matched=vec(n,()=>-1)
    function visit(x,seen){
      for(const i of adj[x]){
        const y=dst(i)
        if(seen.has(y)) continue
        seen.add(y)
        if(matched[y]<0||visit(src(matched[y]),seen)){matched[y]=i;return true}
      }
      return false
    }
    for(let i=0;i<n;i++)assert(visit(i,new Set()))
    for(const i of matched){adj[src(i)].delete(i);put(i,k)}
  }
}
function pathSort(tokens,path,rank,edge){
  for(let t=0;t<path.length;t++) for(let i=t%2;i+1<path.length;i+=2){
    const x=path[i], y=path[i+1]
    assert(edge(x,y))
    if(rank[tokens[x]]>rank[tokens[y]]) exchange(tokens,x,y)
  }
}
const inv=p=>{const q=[];p.forEach((v,i)=>q[v]=i);return q}
function reverse(tokens,path,edge){
  const target={}
  path.forEach((p,i)=>target[tokens[p]]=-i)
  pathSort(tokens,path,target,edge)
}
// Simulate physical tile columns with a local h by h Cartesian route for every packing.
function route(h,a,small=false){
  const q=h/4, l=Math.min(a,Math.log2(q)), M=2**a, d=2**l, L=q*h, V=M*L
  const chunks=[]
  for(let j=0;j<a;j+=l) chunks.push(Math.min(l,a-j))
  const radix=chunks.map(z=>2**z).concat([L])
  const stages=2*radix.length-1
  const requested=small?vec(V,i=>V-1-i):shuffle(vec(V))
  const plan=schedule(requested,radix)
  const at=(v,c,i)=>v*h*h+c*h+i
  const pos=(u,i)=>at(u,Math.floor(i/h),i%h)
  const sigma=v=>Math.floor(v/d)+v%d*(M/d) // first coordinate stored in least significant bits
  const slot=i=>pos(i%M,Math.floor(i/M))
  const target=inv(requested)
  const token=vec(M*h*h), links=new Map()
  const add=(x,y)=>{assert(!links.has(x)&&!links.has(y)&&x!==y);links.set(x,y);links.set(y,x)}
  const col=(x,y,t)=>y*(q/d)+t
  for(let v=0;v<M;v++){
    const x=v%d
    for(let y=x+1;y<d;y++)for(let t=0;t<q/d;t++)
      add(at(v,col(x,y,t),0),at(v-x+y,col(y,x,t),0))
    for(let c=0;c<q;c++) add(at(v,c,h-1),at(sigma(v),q+c,h-1))
  }
  assert(links.size<=3*M*q)
  const local=(x,y)=>Math.floor(x/(h*h))===Math.floor(y/(h*h)) &&
    Math.abs(x%h-y%h)+Math.abs(Math.floor(x/h)-Math.floor(y/h))===1
  const edge=(x,y)=>local(x,y)||links.get(x)===y
  function pack(v,arr){
    const base=v*h*h, old=token.slice(base,base+h*h)
    const goal=arr.concat(old.slice(arr.length))
    const index=new Map(goal.map((w,i)=>[w,i]))
    const steps=schedule(old.map(w=>index.get(w)),[h,h])
    for(let j=0;j<3;j++){
      const ranks={}
      for(let i=0;i<h*h;i++)ranks[token[base+i]]=steps[j][i]
      for(let r=0;r<h;r++)pathSort(token,vec(h,i=>base+(j===1?i*h+r:r*h+i)),ranks,local)
    }
    assert.deepEqual(token.slice(base,base+h*h),goal)
  }
  let labels=vec(M)
  function rotate(fwd){
    const swapBanks=()=>{for(let v=0;v<M;v++){
      const base=v*h*h
      pack(v,token.slice(base+L,base+2*L).concat(token.slice(base,base+L)))
    }}
    if(!fwd)swapBanks()
    for(let v=0;v<M;v++)for(let c=0;c<q;c++)
      reverse(token,vec(h,i=>at(v,c,i)).concat(vec(h,i=>at(sigma(v),q+c,h-1-i))),edge)
    if(fwd)swapBanks()
    const back=inv(vec(M,sigma))
    labels=labels.map(fwd?sigma:x=>back[x])
  }
  function work(slotIndex){return pos(labels[slotIndex%M],Math.floor(slotIndex/M))}
  let expected=vec(V,slot)
  let rotations=0
  for(let j=0;j<stages;j++){
    const aim=Math.min(j,stages-1-j,chunks.length-1)
    while(rotations<aim){rotate(true);rotations++}
    while(rotations>aim){rotate(false);rotations--}
    const next=inv(plan[j]).map(i=>expected[i])
    if(j===chunks.length){
      for(let v=0;v<M;v++)pack(labels[v],vec(L,i=>next[v+i*M]))
    } else {
      const last={},now={}
      for(let i=0;i<V;i++){last[next[i]]=labels[i%M];now[expected[i]]=labels[i%M]}
      const mid={}
      for(let u=0;u<M;u+=d){
        const list=vec(d*L,i=>token[pos(u+Math.floor(i/L),i%L)])
        color(L,d,list,i=>now[i]-u,i=>last[i]-u,(i,k)=>mid[i]=u+Math.floor(k/(L/d)))
      }
      for(const pass of [mid,last]){
        for(let v=0;v<M;v++){
          const xs=vec(L,i=>token[pos(v,i)])
          xs.forEach(x=>assert.equal(Math.floor(pass[x]/d),Math.floor(v/d)))
          xs.sort((x,y)=>pass[x]-pass[y])
          pack(v,xs)
        }
        for(let v=0;v<M;v++){
          const x=v%d
          for(let y=x+1;y<d;y++)for(let t=0;t<q/d;t++)
            reverse(token,vec(h,i=>at(v,col(x,y,t),h-1-i)).concat(vec(h,i=>at(v-x+y,col(y,x,t),i))),edge)
        }
      }
      for(let v=0;v<M;v++)pack(labels[v],vec(L,i=>next[v+i*M]))
    }
    expected=next
    for(let i=0;i<V;i++)assert.equal(token[work(i)],next[i])
  }
  assert.deepEqual(labels,vec(M))
  for(let i=0;i<V;i++)assert.equal(token[slot(i)],slot(target[i]))
  assert.equal(new Set(token).size,token.length)
  console.log('tile side',h,'binary label bits',a,'work slots',V,'extra edges',links.size/2,'OK')
}
let cases=0
for(const p of perms(vec(8))){
  const plan=schedule(p,[2,2,2])
  assert.deepEqual(vec(8,i=>plan.reduce((x,st)=>st[x],i)),p)
  cases++
}
console.log('binary Cartesian permutations checked',cases)
for(const [h,a] of [[8,2],[8,4],[16,2],[16,4],[32,4]]){
  route(h,a,true);route(h,a)
}
// Every endpoint pair and permutation for two paths on four vertices each.
function testPair(h,p,q,target){
  const t=vec(2*h), goal=inv(target)
  const adj=(x,y)=>Math.floor(x/h)===Math.floor(y/h)&&Math.abs(x-y)===1 ||
    (x===p&&y===q+h)||(y===p&&x===q+h)
  const path=b=>vec(h,i=>i+b*h)
  const arm=(b,a)=>vec(Math.max(h-a,a+1),i=>b*h+a+(h-a>a?i:-i))
  const arms=[arm(0,p),arm(1,q)]
  const cap=Math.ceil(h/2)
  for(let k=0;k<2;k++){
    let size
    for(let b=0;b<2;b++){
      const xs=t.slice(b*h,(b+1)*h)
      const cross=xs.filter(v=>Math.floor(target[v]/h)!==b).slice(0,cap)
      if(b===0)size=cross.length
      else assert.equal(size,cross.length)
      const desired=[]
      cross.forEach((v,i)=>desired[v]=arms[b][i])
      const rest=path(b).filter(x=>!arms[b].slice(0,size).includes(x))
      xs.filter(v=>!cross.includes(v)).forEach((v,i)=>desired[v]=rest[i])
      pathSort(t,path(b),desired,adj)
    }
    reverse(t,arms[0].slice(0,size).reverse().concat(arms[1].slice(0,size)),adj)
  }
  for(let b=0;b<2;b++)pathSort(t,path(b),target,adj)
  assert.deepEqual(t,goal)
}
let pairs=0
for(let h=1;h<=4;h++)for(const target of perms(vec(2*h)))for(let p=0;p<h;p++)for(let q=0;q<h;q++){
  testPair(h,p,q,target)
  pairs++
}
console.log('group path layouts and permutations checked',pairs)
