import base64, json, os
F=['steps_nb.py','band_data.py','fit_run.py','sets.py','score.py','judge.py','patchset.py']; md=lambda *t: dict(cell_type='markdown',metadata={},source='\n'.join(t)); code=lambda t,**m: dict(cell_type='code',metadata=m,execution_count=None,outputs=[],source=t)
blob=lambda p: '\n'.join((lambda s:[s[i:i+20000] for i in range(0,len(s),20000)])(base64.b64encode(open(p,'rb').read()).decode()))
hide={'cellView':'form'}
C=[md('# Do our patches help the spiral fit?','',
 'Two short fits of slices 8500 to 9500 of PHerc. 0826 on a free T4: one with our 980 patches, one without. Same settings, same seed, same number of steps.','',
 '**How to run it:** choose **Runtime, Run all**, and allow Google Drive when it asks. Nothing needs to be edited. Keep the tab open. It takes under 3 hours. If you are cut off, choose Run all again: it goes on from the last copy (one every 5 minutes, folder `spiral_patch_test` in your Drive, up to 2 GB while it runs).','',
 '**The rule, written before the first run.** Neither fit sees 141,617 points on 786 held-out sheets (ROSSAAT, CC BY-NC 4.0) and 2,367 points on 32 ATLAS-15k sheets. All points of one sheet should land on the same fitted surface. A point that lands on another one, or on none, is wrong.','',
 '- **Passed:** at least 5 points fewer wrong with our patches, the 95 % range of the difference stays below 0, and the ATLAS sheets point the same way.','- **Against us:** at least 5 points more wrong, and the range stays above 0.','- **Not decided:** everything else. It is one fit each. Published repeats of full fits differed by up to 1.8 points, which makes up to 2.7 points plain luck. These fits are shorter, so anything under 5 points counts as possible luck.','- **Doesn\'t count:** fewer than 1,500 steps, or more than 80 % wrong without patches (an unfitted spiral gets 95 %).','',
 'Step size alone can\'t win here: that\'s why the winding ladders of the original repository are only reported. An unfitted spiral scores as well on them as a finished fit.','',
 'The settings and the starting script come from `kaggle/pcu-0826` in Jashann/vesuvius-scrolling (MIT). The fit is villa\'s `spiral-fitting` (MIT), commit 6bbe6e2.'),
 code("#@title 1. Google Drive\nimport os\nfrom google.colab import drive\ndrive.mount('/content/drive')",**hide)]
w="#@title 2. The programs, our patches and the held-out points (packed into this notebook)\nimport base64, os, sys\nos.makedirs('/content/band', exist_ok=True)\ndef put(name, text): open('/content/band/' + name, 'wb').write(base64.b64decode(text.replace('\\n', '')))\n"
for f in F: s=open('src/'+f).read(); assert "'''" not in s; w+=f"\nopen('/content/band/{f}', 'w').write(r'''{s}''')\n"
C.append(code(w,**hide))
for f in ('band.patches','holdout.bin'): C.append(code(f"#@title Data: {f}\nput('{f}', r'''\n{blob(f)}''')",**hide))
C+=[code("#@title 3. Install villa's fit\nsys.path.insert(0, '/content/band')\nimport steps_nb as S\nS.setup()",**hide),code('#@title 4. Download the band (about 3 GB of reading, 1.5 GB kept)\nS.data()',**hide),code('#@title 5. Time the first 100 steps and set the number of steps\nsteps = S.estimate()',**hide),code('#@title 6. The two fits\nS.fits(steps)',**hide),code('#@title 7. The result\nS.result(steps)',**hide)]
import hashlib
for i,c in enumerate(C): c['id']=f'c{i:02d}'
json.dump(dict(nbformat=4,nbformat_minor=5,metadata=dict(accelerator='GPU',colab=dict(gpuType='T4',provenance=[],name='spiral_patch_test.ipynb'),kernelspec=dict(name='python3',display_name='Python 3'),language_info=dict(name='python')),cells=C),open('spiral_patch_test.ipynb','w'),indent=0); print(os.path.getsize('spiral_patch_test.ipynb')/1e6,'MB')
