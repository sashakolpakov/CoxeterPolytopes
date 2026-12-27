#pragma once
// A disjoint product is in every tail beginning at a finite label.
// No rounding criterion identifies an actual label. The test only
// chooses a disjunction, which is then explored on both sides.
inline long long ct_forests=0,ct_lost=0;
// Select a pivot across a contact gap with one fixed finite
// profile. Keep both closed halves, including the entire gap. This
// changes the order only, without recording a new label restriction.
inline long long mp_splits=0;
template<class Visit> bool mixed_pivot(vector<Wall>& ws,Visit visit){
    if(n<9||n>10||fold||!contact_split||ws.size()<2)return false;
    i64 mid=0,best=unit/65536;int which=-1;
    for(int a=0;a<int(ws.size());++a){
        auto& w=ws[a];
        if(!w.p->dotted||w.y.h-w.y.l<=best)continue;
        for(auto& v:ws)if(!v.p->dotted){
            vector<Range> pieces;
            allowed_y(w,v,&pieces);
            for(int k=1;k<int(pieces.size());++k){
                i64 left=pieces[k-1].hi,right=pieces[k].lo;
                if(left<w.y.l||right>w.y.h||right-left<=best)continue;
                best=right-left;mid=(left+right)/2;which=a;
            }
        }
    }
    if(which<0)return false;
    ++mp_splits;
    Wall saved=ws[which];
    assert(saved.y.l<mid&&mid<saved.y.h);
    for(I part:{I::raw(saved.y.l,mid),I::raw(mid,saved.y.h)}){
        ws[which]=Wall(*saved.p,part);
        if(ws[which].possible)visit();
        if(stop_now())break;
    }
    ws[which]=saved;
    return true;
}
template<class Visit> bool split_contacts(const vector<Wall>& ws,Visit visit){
    int ia=-1,ib=-1,label=0;
    i64 best=0;
    for(size_t j=1;j<ws.size();++j)for(size_t i=0;i<j;++i){
        const Wall& a=ws[i]; const Wall& b=ws[j];
        if(!a.p->dotted||!b.p->dotted)continue;
        int x=a.anchor,y=b.anchor;
        if(upper_label[x][y])continue;
        I z=a.z*b.z;
        I g=contact(a,b);
        if(g.h<0)return true;
        int start=max(2,lower_label[x][y]);
        int last=min({cutoff,contact_split+1,flag_tail?3:cutoff});
        if(start>last||g.l>(cosines[last]*z).h)continue;
        int allowed=permitted_links(a,b);
        for(int m=start;m<=last;++m){
            if(m<=6&&!(allowed&bit(m-2)))continue;
            I v=cosines[m]*z;
            if(v.h<g.l)continue;
            if(v.l>g.h)break;
            I next=(flag_tail&&m==3)?I(1):cosines[m+1];
            if(g.h<(next*z).l)break;
            i64 width=min(a.y.h-a.y.l,b.y.h-b.y.l);
            if(width>best){best=width;ia=x;ib=y;label=m;}
            break;
        }
    }
    if(!label)return false;
    ++labeled;
    int low=lower_label[ia][ib];
    upper_label[ia][ib]=upper_label[ib][ia]=label;
    visit();
    upper_label[ia][ib]=upper_label[ib][ia]=0;
    lower_label[ia][ib]=lower_label[ib][ia]=label+1;
    if(!stop_now())visit();
    lower_label[ia][ib]=lower_label[ib][ia]=low;
    return true;
}
