from pathlib import Path
q=Path('seven84scalar.cpp').read_text()
q=q.replace('int leader[dim],signs;', 'int leader[dim];string signs;').replace('if(((signs>>i)^(signs>>h))&1)','if(signs[i]!=signs[h])').replace('lists[2][7][7]','lists[4][7][7]')
i=q.index('    for(int k=0;k<4;k++){')
j=q.index('  for(auto& A:lists)',i)
q=q[:i]+'''    for(int c=0;c<4;c++){
      for(int k=0;k<4;k++){
        int *v=k==0?z.a:k==1?z.b:k==2?z.c:z.d;
        fs>>v[0]>>v[1];
      }
      assert(mod(z.n/2-z.a[0]*z.b[1]+z.a[1]*z.b[0])==0);
      lists[c][z.a[0]][z.a[1]].push_back(z);
    }
  }
'''+q[j:]
q=q.replace('signs=atoi(argv[1]);','signs=argv[1];').replace('lists[(signs>>i)&1]',"lists[signs[i]-'0']").replace('for(int c=1;c<7;c++){','for(int c:{1,6}){')
q=q.replace('  for(int code=1;code<N6;code++){','''  for(int nz=2;nz>=0;nz--){
  for(int code=1;code<N6;code++){''').replace('    if(!first())continue;','''    int zn=0;for(auto& r:A)if(r[0]+r[1]==0)zn++;
    if(zn!=nz||!first())continue;''').replace('  cerr<<"leading "', '''  cerr<<"nz "<<nz<<" leading "<<count<<" solutions "<<nsol<<" covered "<<finished<<" remaining "<<reps-finished<<" time "<<(double)clock()/CLOCKS_PER_SEC<<endl;
  if(finished==reps)break;
  }
  cerr<<"leading "''')
q=q.replace('        cout<<id;', '''        if(id<0)return;
        cout<<id;''')
Path('seven84B.cpp').write_text(q)
