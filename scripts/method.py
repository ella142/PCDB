from network import *
import pymysql,collections
for i in range(4):
    try:
        with pymysql.connect(host='sql.crystallography.net',user='cod_reader',database='cod',connect_timeout=23,read_timeout=130) as db:
            with db.cursor() as c:
                q="SELECT file,method,svnrevision FROM data ORDER BY file"
                c.execute(q);s=c.fetchall()
                print(utc(),q,len(s),collections.Counter(r[1] for r in s))
                new=set((P/'database/new_ids.lst').read_text().splitlines())
                print('new',collections.Counter(r[1] for r in s if str(r[0]) in new))
                (P/'database/live_method.tsv').write_text(''.join(f"{k}\t{m or ''}\t{r}\n" for k,m,r in s))
                break
    except Exception as e:print(utc(),e);time.sleep(4)

