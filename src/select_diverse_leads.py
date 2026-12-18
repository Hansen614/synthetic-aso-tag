import edlib

def distance(a,b):return sum(x!=y for x,y in zip(a,b)) if len(a)==len(b) else edlib.align(a,b)['editDistance']
def select(df,n_primary=3,n_backup=3,min_distance=5):
    result=df.copy(); result['lead_group']='not_selected';selected=[]
    for idx,row in result.iterrows():
        if not row['eligible']:continue
        if all(distance(row['core'],s)>=min_distance for s in selected):
            result.loc[idx,'lead_group']='primary' if len(selected)<n_primary else 'backup';selected.append(row['core'])
        if len(selected)==n_primary+n_backup:break
    if len(selected)<n_primary+n_backup:raise ValueError('insufficient diverse primary/backup leads')
    return result
