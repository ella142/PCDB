from bulk import *
# Query all IDs absent from the static archive, including those with no method label.
todo=ids('new_ids.lst')
def do_batch(arg):
    n,group=arg
    group=[i for i in group if not (C/(i+'.cif')).exists()]
    if not group:return
    transfer((n,group))
    missing=[i for i in group if not (C/(i+'.cif')).exists()]
    # If the mirror rejects or truncates a large response, bisect only its
    # missing members. This keeps retries focused and reduces response size.
    if len(missing)>1:
        middle=len(missing)//2
        do_batch((n*2+1,missing[:middle]))
        do_batch((n*2+2,missing[middle:]))
    elif missing:
        for attempt in range(2):
            transfer((n*10+attempt+1,missing))
            missing=[i for i in missing if not (C/(i+'.cif')).exists()]
            if not missing:break
if __name__=='__main__':
    for step in range(4):
        left=sorted(todo-{p.stem for p in C.glob('*.cif')},reverse=bool(step%2))
        if not left:break
        size=48
        # No more than two bulk downloads in flight. Reuse every verified member.
        chunks=[left[n:n+size] for n in range(0,len(left),size)]
        print(utc(),'unscanned new records',len(left),'batches',len(chunks))
        with concurrent.futures.ThreadPoolExecutor(2) as ex:
            list(ex.map(do_batch,((i if step<3 else i+404,g) for i,g in enumerate(chunks))))
    print('remaining',len(todo-{p.stem for p in C.glob('*.cif')}))

