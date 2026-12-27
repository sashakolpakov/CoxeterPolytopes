#pragma once
// Closed subdivisions of actual data at a numbered original direction.
// Tokens iF, iP, iYxxxx, iLxxxx or iCj, followed by a sign bit.
// Y is in units of 1/16384. F means finite, P pure, Cj contact at j,
// L tests the finite opening label (a dotted label counts as infinity).
struct Stratum{
    int i; char tag; int value; bool side;
};
inline vector<Stratum> region;
inline string selection;
inline void read_region(string word){
    assert(!word.empty()&&region.empty()&&selection.empty());
    selection=word;
    istringstream tokens(word);
    string term;
    while(getline(tokens,term,',')){
        string::size_type j=0;
        int i=stoi(term,&j)-1;
        char tag=term.at(j);
        int side=term.back()-'0';
        assert(side==0||side==1);
        string digits=term.substr(j+1,term.size()-j-2);
        int value=digits.empty()?0:stoi(digits);
        assert((tag=='F'||tag=='P')?digits.empty():
               tag=='Y'?0<value&&value<16384:tag=='L'?2<=value&&value<=cutoff:
               tag=='C'?1<=value&&value<=n:tag=='T'?0<value&&value<energy_limit:false);
        assert(0<=i&&i<n);
        region.push_back({i,tag,value,side!=0});
    }
}
// The two branches overlap at equal real distance. Missing values
// (finite opening) have parameter one throughout this subdivision.
inline bool restrict_region(const Profile& p,I& band){
    for(const auto& cut:region)if(p.mask&bit(cut.i)){
        bool inside=false;
        switch(cut.tag){
          case 'T':continue;
          case 'F':inside=!p.dotted;break;
          case 'P':inside=countbits(p.contact)==1;break;
          case 'C':inside=(p.contact&bit(cut.value-1))!=0;break;
          case 'L':inside=!p.dotted&&max(p.m[cut.i],2)<=cut.value;break;
          case 'Y':{
              i64 v=cut.value*(unit/16384);
              if(cut.side)band.h=min(band.h,v);
              else band.l=max(band.l,v);
              if(band.l>band.h)return false;
              continue;
          }
          default:throw invalid_argument("bad split");
        }
        if(inside!=cut.side)return false;
    }
    return true;
}
