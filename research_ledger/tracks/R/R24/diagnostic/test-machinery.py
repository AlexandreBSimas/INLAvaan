import tempfile,pathlib,zipfile,namespace as n
p={'R_LIBS_USER':'/old/user','R_LIBS':'/old/lib','BLIS_NUM_THREADS':'4','SOME_OTHER':'x'};lib=pathlib.Path('/retained/library');f=n.env_for('failed',p,lib);s=n.env_for('successful',p,lib)
assert f['R_LIBS_USER']==str(lib) and s['R_LIBS_USER']==p['R_LIBS_USER'];assert f['R_LIBS']==s['R_LIBS']==str(lib)+':/old/lib';assert f['BLIS_NUM_THREADS']=='1' and s['BLIS_NUM_THREADS']=='4';assert n.env_for('successful',{},lib).get('R_LIBS_USER') is None;assert n.env_for('successful',{},lib)['R_LIBS'].endswith(':');assert p['R_LIBS_USER']=='/old/user'
with tempfile.TemporaryDirectory() as t:
 t=pathlib.Path(t);e=t/'e';e.mkdir();(e/'test.txt').write_text('test');n.seal(e,t/'a.zip');assert n.h.verify(t/'a.zip')[1]>0
print('PASS: launcher transforms, unset handling, no parent mutation, manifest sealing. No R runtime.')
