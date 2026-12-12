"""Participant-held-out replay for the three primary models.
Usage: python clinical_validation.py inputs.csv splits.csv out.csv
Inputs are not included. See README. Requires NumPy and scikit-learn.
"""
import csv, sys
from pathlib import Path
import numpy as np
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

def read(path):
    with open(path, encoding='utf-8-sig', newline='') as fp:
        return list(csv.DictReader(fp))

def replay(inputs, assignments):
    participants = sorted(read(inputs), key=lambda r: r['alias'])
    ids = [p['alias'] for p in participants]
    assert len(ids) == len(set(ids)) == 47
    y = np.array([int(p['mdd']) for p in participants])
    assert set(y) == {0, 1} and y.sum() == 20
    splits = read(assignments)
    assert len(splits) == 3*len(ids)
    features = ['age','sex_male','education_years','old_power','old_slope']
    X = np.array([[float(p[f] or 'nan') for f in features] for p in participants])
    output = []
    for name, cols in [('D',[0,1,2]),('O',[3,4]),('D+O',[0,1,2,3,4])]:
        fold_aucs = []
        for scope in ['LOSO','20261115','20261116','20261117']:
            if scope == 'LOSO':
                group = np.asarray(ids)
            else:
                lookup = {s['alias']:s['fold'] for s in splits if s['scope']==scope}
                assert set(lookup)==set(ids) and len(set(lookup.values()))==5
                group = np.asarray([lookup[k] for k in ids])
            prediction = np.full(len(ids),np.nan)
            for fold in sorted(set(group)):
                test = group == fold
                model = make_pipeline(SimpleImputer(strategy='median'), StandardScaler(),
                    LogisticRegression(C=1, class_weight='balanced', solver='lbfgs',
                        tol=1e-10, max_iter=2000, random_state=20261106))
                model.fit(X[~test][:,cols],y[~test])
                prediction[test] = model.predict_proba(X[test][:,cols])[:,1]
                if scope != 'LOSO':
                    fold_aucs.append(roc_auc_score(y[test],prediction[test]))
            assert np.isfinite(prediction).all()
            for k,f,s in zip(ids,group,prediction):
                output.append([scope,f,k,name,int(s>=0.5),s])
            if scope == 'LOSO':
                print(name,'LOSO correct',sum((prediction>=0.5)==y),
                      'pooled AUROC %.4f'%roc_auc_score(y,prediction))
        print(name,'mean within-fold AUROC %.4f'%np.mean(fold_aucs))
    return output

if __name__ == '__main__':
    rows = replay(sys.argv[1],sys.argv[2])
    with Path(sys.argv[3]).open('x',encoding='utf-8',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['scope','fold','alias','config','prediction','score'])
        writer.writerows(rows)
