(function(){
function rng(a){return function(){a|=0;a=a+0x6D2B79F5|0;var t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
var N=3400;
function circle(cx,cy,r,n,wob,ph,R){var p=[];for(var k=0;k<=n;k++){var a=k/n*Math.PI*2;var rr=r*(1+(wob||0)*(Math.sin(3*a+(ph||0))*.6+Math.sin(5*a+2*(ph||0))*.4));p.push([cx+rr*Math.cos(a),cy+rr*Math.sin(a)*(R||1)])}return p}
function len(pl){var L=0;for(var i=1;i<pl.length;i++)L+=Math.hypot(pl[i][0]-pl[i-1][0],pl[i][1]-pl[i-1][1]);return L}
function sample(pl,m){var L=len(pl),out=[];if(m<1)return out;var step=L/m,acc=0,seg=0,pos=0;for(var k=0;k<m;k++){var d=k*step;while(seg<pl.length-2&&acc+Math.hypot(pl[seg+1][0]-pl[seg][0],pl[seg+1][1]-pl[seg][1])<d){acc+=Math.hypot(pl[seg+1][0]-pl[seg][0],pl[seg+1][1]-pl[seg][1]);seg++}var a=pl[seg],b=pl[seg+1],sl=Math.hypot(b[0]-a[0],b[1]-a[1])||1,u=Math.min(1,(d-acc)/sl);out.push([a[0]+(b[0]-a[0])*u,a[1]+(b[1]-a[1])*u])}return out}
function build(lines,fills,R,frac){
  var Lt=0;lines.forEach(function(l){Lt+=len(l)});var nl=Math.round(N*frac),P=[],part=[],typ=[];
  lines.forEach(function(l){var m=Math.max(2,Math.round(nl*len(l)/Lt));var s=sample(l,m);var base=P.length;s.forEach(function(q,k){P.push(q);part.push(k<s.length-1?base+k+1:-1);typ.push(0)})});
  while(P.length>N){P.pop();part.pop();typ.pop()}
  for(var k=0;k<part.length;k++)if(part[k]>=P.length)part[k]=-1;
  var i=0;while(P.length<N){var f=fills[Math.floor(R()*fills.length)];P.push([f[0]+(R()-.5)*f[2],f[1]+(R()-.5)*f[2]]);part.push(-1);typ.push(f[3]||1);i++}
  return {P:P,part:part,typ:typ}}
function stages(cx,cy,S){
  var out=[],R;
  // 0 molecule: DNA helix + rings
  R=rng(7);var L=[],F=[];
  var ax=-0.5,len0=S*2.1;for(var s=0;s<2;s++){var pl=[];for(var k=0;k<=160;k++){var u=k/160-0.5,x=u*len0,y=Math.sin(u*Math.PI*5.2+s*Math.PI)*S*.16;pl.push([cx+x*Math.cos(ax)-y*Math.sin(ax),cy+x*Math.sin(ax)+y*Math.cos(ax)])}L.push(pl)}
  for(var k=0;k<34;k++){var u=k/33-0.5,x=u*len0,y1=Math.sin(u*Math.PI*5.2)*S*.16,y2=-y1;L.push([[cx+x*Math.cos(ax)-y1*Math.sin(ax),cy+x*Math.sin(ax)+y1*Math.cos(ax)],[cx+x*Math.cos(ax)-y2*Math.sin(ax),cy+x*Math.sin(ax)+y2*Math.cos(ax)]])}
  for(var m=0;m<11;m++){var a=R()*6.28,d=S*(.45+R()*.75),mx=cx+Math.cos(a)*d*1.25,my=cy+Math.sin(a)*d*.85,sc=S*(.05+R()*.05),rot=R()*6.28,hex=[];for(var v=0;v<=6;v++){var t=rot+v*Math.PI/3;hex.push([mx+sc*Math.cos(t),my+sc*Math.sin(t)])}L.push(hex);F.push([hex[0][0],hex[0][1],6,1]);F.push([hex[3][0],hex[3][1],6,1]);var t=rot,e=[hex[0][0]+sc*1.1*Math.cos(t),hex[0][1]+sc*1.1*Math.sin(t)];L.push([hex[0],e]);F.push([e[0],e[1],7,1])}
  for(var k=0;k<60;k++){var a=R()*6.28,d=S*(.2+R()*1.2);F.push([cx+Math.cos(a)*d*1.3,cy+Math.sin(a)*d*.9,4,2])}
  out.push(build(L,F,R,.86));
  // 1 cell
  R=rng(11);L=[];F=[];
  L.push(circle(cx,cy,S,400,.035,0.4,.86));L.push(circle(cx,cy,S*.965,400,.035,0.4,.86));
  var nx=cx+S*.12,ny=cy-S*.05,nr=S*.3;L.push(circle(nx,ny,nr,200,.02,1.3));L.push(circle(nx,ny,nr*.94,200,.02,1.3));
  for(var k=0;k<160;k++){var a=R()*6.28,d=Math.sqrt(R())*nr*.88;F.push([nx+Math.cos(a)*d,ny+Math.sin(a)*d,5,1])}
  F.push([nx+nr*.25,ny-nr*.15,nr*.35,3]);F.push([nx+nr*.25,ny-nr*.15,nr*.3,3]);
  for(var e=0;e<5;e++){var r0=nr*(1.25+e*.17),a0=-1.2+e*.15,a1=a0+2.6-e*.2,pl=[];for(var k=0;k<=80;k++){var a=a0+(a1-a0)*k/80;var rr=r0+Math.sin(a*9+e)*S*.012;pl.push([nx+rr*Math.cos(a),ny+rr*Math.sin(a)])}L.push(pl)}
  var mpos=[[-.55,.25,.4],[-.45,-.35,-.6],[.15,.6,.1],[.62,.28,1.2],[-.1,-.62,.3],[-.7,-.02,1.5]];
  mpos.forEach(function(q){var mx=cx+q[0]*S,my=cy+q[1]*S*.86,rot=q[2],a=S*.13,b=S*.05,pl=[];for(var k=0;k<=60;k++){var t=k/60*6.28;var x=a*Math.cos(t),y=b*Math.sin(t);pl.push([mx+x*Math.cos(rot)-y*Math.sin(rot),my+x*Math.sin(rot)+y*Math.cos(rot)])}L.push(pl);var z=[];for(var k=0;k<=12;k++){var x=-a*.8+k*a*1.6/12,y=(k%2?1:-1)*b*.7;z.push([mx+x*Math.cos(rot)-y*Math.sin(rot),my+x*Math.sin(rot)+y*Math.cos(rot)])}L.push(z)});
  for(var k=0;k<14;k++){var a=R()*6.28,d=S*(.5+R()*.38);L.push(circle(cx+Math.cos(a)*d,cy+Math.sin(a)*d*.86,S*(.02+R()*.025),24))}
  for(var k=0;k<90;k++){var a=R()*6.28,d=S*(.4+R()*.5);F.push([cx+Math.cos(a)*d,cy+Math.sin(a)*d*.86,3,2])}
  out.push(build(L,F,R,.78));
  // 2 tissue
  R=rng(23);L=[];F=[];var hs=S*.2,V={};
  function vk(i,j){var k=i+','+j;if(!V[k]){var x=cx+i*0.5*hs,y=cy+(j*Math.sqrt(3)/2*hs);V[k]=[x+(R()-.5)*hs*.5,y+(R()-.5)*hs*.5]}return V[k]}
  for(var i=-6;i<=6;i++)for(var j=-9;j<=9;j++){if((i+j)%2)continue;var ccx=cx+i*1.5*hs,ccy=cy+j*Math.sqrt(3)/2*hs;var dd=Math.hypot((ccx-cx)/1.3,(ccy-cy)/1.0);if(dd>S*1.0)continue;
    var vs=[vk(2*i+1,j),vk(2*i,j+1),vk(2*i-1,j+1)];
    var poly=[[1,0],[.5,1],[-.5,1],[-1,0],[-.5,-1],[.5,-1]].map(function(o){return vk(Math.round(2*i+2*o[0]),j+o[1])});
    poly=[vk(3*i+2,j),vk(3*i+1,j+1),vk(3*i-1,j+1),vk(3*i-2,j),vk(3*i-1,j-1),vk(3*i+1,j-1)];poly.push(poly[0]);L.push(poly);
    var gx=0,gy=0;poly.slice(0,6).forEach(function(q){gx+=q[0];gy+=q[1]});gx/=6;gy/=6;L.push(circle(gx,gy,hs*.22,16));F.push([gx,gy,hs*.28,1]);F.push([gx,gy,hs*.2,1])}
  out.push(build(L,F,R,.8));
  // 3 system: branching
  R=rng(41);L=[];F=[];
  function br(x,y,a,l,d,w){var x2=x+Math.cos(a)*l,y2=y+Math.sin(a)*l,pl=[];for(var k=0;k<=8;k++){var u=k/8,bend=Math.sin(u*Math.PI)*l*.08*(R()-.5)*2;pl.push([x+(x2-x)*u+Math.cos(a+1.57)*bend,y+(y2-y)*u+Math.sin(a+1.57)*bend])}L.push(pl);if(d>=6){F.push([x2,y2,8,1]);F.push([x2,y2,5,1]);return}if(d<3)L.push(pl.map(function(q){return[q[0]+w,q[1]]}));var sp=.32+R()*.22;br(x2,y2,a-sp,l*(.7+R()*.1),d+1,w*.7);br(x2,y2,a+sp,l*(.7+R()*.1),d+1,w*.7);if(d==1)br(x2,y2,a+(R()-.5)*.3,l*.6,d+2,w*.5)}
  br(cx,cy+S*.98,-Math.PI/2,S*.42,0,5);
  out.push(build(L,F,R,.86));
  return out}
window.PART=function(canvas,opt){
  if(opt.N)N=opt.N;
  var ctx=canvas.getContext('2d'),W=canvas.width,H=canvas.height,KK=opt.k||1;var st=stages(opt.cx,opt.cy,opt.S);
  var seed=rng(5),swirl=[];for(var i=0;i<N;i++)swirl.push([(seed()-.5)*2,seed()*6.28]);
  function ease(u){return u<.5?4*u*u*u:1-Math.pow(-2*u+2,3)/2}
  return function(s,t){
    ctx.globalCompositeOperation='source-over';ctx.fillStyle=opt.bg;ctx.fillRect(0,0,W,H);
    var k=Math.min(2,Math.floor(s)),u=s-k;if(s>=3){k=2;u=1}var e=ease(Math.max(0,Math.min(1,(u-.2)/.6)));
    var A=st[k],B=st[k+1],near=e<.5?A:B,X=new Float32Array(N),Y=new Float32Array(N);
    for(var i=0;i<N;i++){var a=A.P[i],b=B.P[i],sw=Math.sin(e*Math.PI)*90*swirl[i][0];var dx=b[0]-a[0],dy=b[1]-a[1],dl=Math.hypot(dx,dy)||1;
      X[i]=a[0]+dx*e-dy/dl*sw+Math.sin(t*.9+swirl[i][1])*1.2*KK;Y[i]=a[1]+dy*e+dx/dl*sw+Math.cos(t*.8+swirl[i][1])*1.2*KK}
    ctx.globalCompositeOperation='lighter';
    ctx.strokeStyle=opt.line;ctx.lineWidth=.55*KK;ctx.beginPath();
    for(var i=0;i<N;i++){var j=near.part[i];if(j<0)continue;var d=Math.hypot(X[j]-X[i],Y[j]-Y[i]);if(d<34*KK){ctx.moveTo(X[i],Y[i]);ctx.lineTo(X[j],Y[j])}}ctx.stroke();
    for(var i=0;i<N;i++){var ty=near.typ[i];ctx.fillStyle=ty==1?opt.acc:(ty==3?opt.acc2:opt.dot);var r=(ty==1?1.35:(ty==2?.85:1))*KK;ctx.fillRect(X[i]-r,Y[i]-r,2*r,2*r)}
  }};
})();
