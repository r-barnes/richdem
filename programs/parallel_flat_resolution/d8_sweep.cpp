// Standalone Linux benchmark. g++ -O3 -std=c++17 d8_sweep.cpp -o sweep
// ./sweep 3601 42 95     (side, seed, occupancy percent)
// ./sweep 20 42 95 check (expensive BFS oracle after every root change)
// Only the component containing the forced top-left cell is swept.
// Based on Eisenstat, thesis ch. 5, Fig. 5.2, https://cs.brown.edu/media/filer_public/14/40/144055a9-80d9-4908-b79e-ff8a7e351d5e/eisenstat.pdf
// Unit edges connect active cells to their four corners. A dart is 4*tail+direction.
// Directions NE, SE, SW, NW. R is the right face. q points toward the dual root.
// Reports terminal count, nonzero cyclic changes, side, outer walk length,
// pivots, slack decrements, peak RSS and CPU time. No MPI or output serialization.
//
// Worker-side experiment for boundary_distances() only. No sweep state leaves
// the tile. Integration would keep one summary and one reply per tile.
// The number of changed gaps depends on the mask. A fixed byte budget
// requires a separate encoding policy, even with fixed communication rounds.
//
// Every D8 step factors through a shared corner in two unit steps. Conversely,
// any pair of distinct cells incident to a corner are D8 neighbors. Putting
// corners in the second half of the index space makes the graph implicit.
// The complement of the BFS tree gives a spanning tree of the dual graph.
// Moving the source along the outer face updates both trees in place.
#ifdef NDEBUG
#error "Compile the benchmark with assertions enabled for the verification mode."
#endif
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <random>
#include <unordered_map>
#include <vector>
#include<sys/resource.h>
using namespace std;
int main(int argc,char**argv){
  if(argc<4 || atoi(argv[1])<1 || atoi(argv[1])>15000 || atoi(argv[3])<0 || atoi(argv[3])>100){
    cerr<<"Usage: sweep SIDE(1..15000) SEED OCCUPANCY(0..100) [check]\n";
    return 2;
  }
  int n=atoi(argv[1]),w=n+2,N=w*w,V=2*N;
  mt19937 rng(atoi(argv[2]));
  int pct=atoi(argv[3]);
  bool verify=argc>4;
  vector<unsigned char> mask(V),sl(4*V);
  vector<int> F(V,-1),q;
  vector<signed char> p(V,-1);
  int off[4]={N-w,N,N-1,N-w-1};
  auto head=[&](int a){
    int v=a/4,d=a%4;
    return v<N?v+off[d]:v-off[d^2];
  };
  auto rev=[&](int a){
    return head(a)*4+((a%4)^2);
  };
  // Each spoke borders two cell sides. Index the horizontal and vertical
  // neighbor pairs separately. A face can span many pairs around holes.
  int dr[4]={0,N,-1,N-w};
  auto side=[&](int a){
    int v=a/4,d=a%4;
    return v<N?v+dr[d]:head(a)+dr[(d+1)%4];
  };
  auto R=[&](int a){
    return F[side(a)];
  };
  auto next=[&](int a){
    int v=head(a),d=a%4;
    for(int k=0;k<4;k++){
      int e=(d+5-k)%4;
      if(mask[v]>>e&1)return 4*v+e;
    }
    abort();
  };
  for(int y=1;y<=n;y++)for(int x=1;x<=n;x++){
    int v=y*w+x;
    if(static_cast<int>(rng()%100)>=pct&&v!=w+1)continue;
    mask[v]=15;
    for(int d=0;d<4;d++)mask[v+off[d]]|=1<<(d^2);
  }
  int root=w+1;
  // Initial shortest path tree. p points back toward the parent.
  vector<int> dist(V,-1),todo;
  auto bfs=[&](int s){
    fill(dist.begin(),dist.end(),-1);
    todo.clear();
    todo.push_back(s);
    dist[s]=0;
    for(size_t i=0;i<todo.size();i++){
      int v=todo[i];
      for(int d=0;d<4;d++)if(mask[v]>>d&1){
        int a=4*v+d,u=head(a);
        if(dist[u]<0){
          dist[u]=dist[v]+1;
          todo.push_back(u);
          if(s==root)p[u]=(d^2);
        }
      }
    }
  };
  bfs(root);
  // Label the faces by walking their directed boundary edges.
  vector<int> face;
  for(int v:todo)for(int d=0;d<4;d++)if(mask[v]>>d&1){
    int a=4*v+d;
    sl[a]=1+dist[v]-dist[head(a)];
    if(R(a)<0){
      int b=a;
      do{
        F[side(b)]=face.size();
        b=next(b);
      }
      while(b!=a);
      face.push_back(a);
    }
  }
  if(!verify)vector<int>().swap(dist);
  int start=4*root+3,outer=R(start);
  q.assign(face.size(),-1);
  q[outer]=-2;
  todo.clear();
  todo.push_back(outer);
  for(size_t i=0;i<todo.size();i++){
    int f=todo[i],a=face[f],b=a;
    do{
      int h=R(rev(b));
      if(q[h]==-1&&p[head(b)]!=((b%4)^2)&&p[b/4]!=b%4){
        q[h]=b;
        todo.push_back(h);
      }
      b=next(b);
    }
    while(b!=a);
  }
  assert(todo.size()==face.size());
  vector<int>().swap(todo);
  vector<int>().swap(face);
  // Assign each outer-face dart to the interval between two successive terminals.
  vector<int> terms,edges;
  unordered_map<int,int> gap;
  int t=start;
  do{
    int v=t/4;
    if(v<N&&(v%w==1||v%w==n||v/w==1||v/w==n)&&!(mask[v]&16)){
      terms.push_back(v);
      mask[v]|=16;
    }
    gap[t]=static_cast<int>(terms.size())-1;
    edges.push_back(t);
    t=next(t);
  }
  while(t!=start);
  // diff[j] = twice the D8 distance difference between successive targets.
  int P=terms.size();
  vector<int> diff(P),delta(P),changed;
  vector<char> dirty(P);
  long long K=0;
  int src=0;
  for(int e:edges)diff[gap[e]]+=1-sl[e];
  int f=outer;
  long long piv=0,steps=0,vis=0;
  // Dual tree reroot, then slack updates and primal tree pivots.
  auto evert=[&](int c,int g){
    while(1){
      int b=q[g];
      q[g]=c;
      if(g==f)break;
      assert(b>=0);
      c=rev(b);
      g=R(b);
    }
  };
  auto change=[&](int j,int value){
    if(!dirty[j]){
      dirty[j]=1;
      changed.push_back(j);
    }
    delta[j]+=value;
  };
  // For dart u->v, slack = 1 + dist[u] - dist[v]. Summing 1-slack
  // along a gap telescopes to the target distance difference. Track both
  // orientations, since a bridge occurs twice in the outer walk.
  auto tick=[&](int a){
    if(R(a)==outer)change(gap.at(a),1);
    if(R(rev(a))==outer)change(gap.at(rev(a)),-1);
    sl[a]--;
    sl[rev(a)]++;
    f=R(a);
    steps++;
  };
  // Check the cyclic encoding against an independent BFS on the D8 mask.
  // Starting at the diagonal (distance zero) recovers the entire row.
  auto check_row=[&](){
    vector<int> depth(N,-1), cells{terms[src]};
    depth[terms[src]]=0;
    for(size_t j=0;j<cells.size();j++){
      int v=cells[j];
      for(int dy=-1;dy<=1;dy++)
      for(int dx=-1;dx<=1;dx++){
        int u=v+dy*w+dx;
        if((mask[u]&15) && depth[u]<0){
          depth[u]=depth[v]+1;
          cells.push_back(u);
        }
      }
    }
    int val=0;
    for(int j=0;j<P;j++){
      int k=(src+j)%P;
      assert(depth[terms[k]]>=0 && val==2*depth[terms[k]]);
      val+=diff[k];
    }
    assert(val==0);
  };
  if(verify)check_row();
  int a=start;
  do{
    int b=-1,v=head(a);
    while(1){
      int c=p[v]<0?-1:rev(4*v+p[v]);
      p[v]=b<0?-1:((b%4)^2);
      if(c<0)break;
      evert(rev(c),R(c));
      while(sl[q[f]])tick(q[f]);
      b=q[f];
      v=head(b);
      piv++;
      assert(piv<100LL*V);
    }
    evert(-1,outer);
    while(f!=outer)tick(q[f]);
    if(verify){
      auto save=p;
      bfs(head(a));
      p.swap(save);
      for(int u:todo)for(int d=0;d<4;d++)if(mask[u]>>d&1){
        int e=4*u+d;
        if(sl[e]!=1+dist[u]-dist[head(e)]){
          cerr<<"mismatch "<<a<<" "<<e<<endl;
          return 1;
        }
      }
    }
    // Only touched gaps can have changed their distance differences.
    if(src+1<P&&head(a)==terms[src+1]){
      ++src;
      for(int j:changed){
        diff[j]+=delta[j];
        K+=delta[j]!=0;
        delta[j]=0;
        dirty[j]=0;
      }
      changed.clear();
      if(verify)check_row();
    }
    vis++;
    a=next(a);
  }
  while(a!=start);
  assert(src==P-1);
  cout<<P<<" terminals "<<K<<" changes ";
  rusage r;
  getrusage(RUSAGE_SELF,&r);
  cout<<n<<" "<<vis<<" "<<piv<<" "<<steps<<" "<<r.ru_maxrss<<" KiB "<<double(clock())/CLOCKS_PER_SEC<<" sec\n";
}
