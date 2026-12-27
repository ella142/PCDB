from network import *
import pymysql,json
for i in range(5):
    try:
        with pymysql.connect(host='sql.crystallography.net',user='cod_reader',database='cod',connect_timeout=25,read_timeout=150) as db:
            with db.cursor() as c:
                for q in ['show databases','show tables','show columns from data','show tables from cod_validation']:
                    try:
                        c.execute(q);print(q,c.fetchall(),flush=True)
                    except Exception as e:print(e)
                break
    except Exception as e:print(utc(),e,flush=True);time.sleep(4)

