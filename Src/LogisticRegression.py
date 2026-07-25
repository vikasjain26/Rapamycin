
import pandas as pd
import numpy as np
import os 
import sys
from sklearn.linear_model import LogisticRegression
from sklearn.feature_selection import SelectFromModel
from sklearn.ensemble import RandomForestClassifier
import random
import matplotlib.pyplot as plt
ROOT = r"/Users/vikasjain/Workspace/Python/PhD"
LIB_PATH = "Libraries_and_Tools"
import_Lib_path = os.path.join("/Users/vikasjain/PhD",LIB_PATH)
sys.path.append(import_Lib_path)
import time 
from sklearn.model_selection import train_test_split

from sklearn.model_selection import StratifiedKFold,LeaveOneOut
from sklearn.linear_model import SGDClassifier, ElasticNet
from sklearn.model_selection import GridSearchCV, LeaveOneOut, StratifiedKFold, KFold as sk_KFold

from LielTools import GLM_functions as glm
from LielTools import FileTools 

def get_important_feature(xtrain,ytrain,num_features = None,threshold = -np.inf):
    fs = SelectFromModel(RandomForestClassifier(n_estimators=1000,n_jobs=-1,random_state=1),threshold=threshold,max_features=num_features)
    fs = fs.fit(xtrain,ytrain)
    feature_idx = fs.get_support()
    feature_name = xtrain.columns[feature_idx].tolist()
    return feature_name



def glm_nested_loo(df,y_col_name, x_cols_list,outpath,protien_isotype,lgtransmethod,alpharange,l1range,cvfolds,l1_l2weights_df = None,
                    heatmap_figsize=(12, 8), bar_figsize=(10,8),heatmap_annotate_text=True,cross_valid= False,common_peptide_highlight = [],
                    feat_selection = False,max_features = 10):
    """
    """
    
    
    if feat_selection:
        if isinstance(max_features,int):
            num_feats = range(10,max_features+1,10)
        else:
            num_feats = max_features
            
        feature_results = dict.fromkeys(num_feats)
    else:
        num_feats = [len(x_cols_list)]
        feature_results = dict.fromkeys(num_feats)
        
    for num_feat in feature_results.keys():
        GLM_res_list, GLM_test_res_list = [], []
        l1_wt,alpha_wt=[],[]
        

        for i_index_test in range(len(df.index)):
            ind_train = list(range(len(df.index)))
            ind_train.remove(i_index_test)
            ind_train = np.array(ind_train)
            ind_test = np.array([i_index_test])

            
            print("Test point index :",ind_test)
            
            # standardize the data for each loo iteration
            train_df = df.iloc[ind_train]
                    
        
            start = time.time()
            count =0
            if feat_selection:
                X_train, X_test, y_train, y_test = train_test_split(train_df[x_cols_list], train_df[y_col_name],test_size=0.20, 
                                                                    random_state=1)
                features_names = get_important_feature(X_train,y_train,num_feat)
                current_x_cols = list(features_names)
            else:
                current_x_cols = x_cols_list.copy()
            print("Number of features used for GLM is {}".format(len(current_x_cols)))
            
            s = time.time()
            if cross_valid:
                elasticnetTune = tune_grid_elastic_net(outpath,model_df = df.iloc[ind_train],y_col_name=y_col_name,x_cols_list = current_x_cols,
                                model_name=f"GLM_{protien_isotype}_{lgtransmethod}",alphas=alpharange,l1s=l1range,cv_folds=cvfolds)
            
                elasticnetTune = elasticnetTune.astype(float)
                maxelasticnettune = elasticnetTune.idxmax(axis =1)
                alpha = maxelasticnettune.index[0]
                l1 = maxelasticnettune.iloc[0]

                alpha_wt.append(alpha)
                l1_wt.append(l1)
                
            else:
                # alpha = l1_l2weights_df.at[i_index_test,"Alpha"]
                # l1 =  l1_l2weights_df.at[i_index_test,"L1"]
                alpha = 0.01
                l1 = 0.03

            trainres,testres = glm.glm_LOO_LR(df, y_col_name, current_x_cols,ind_train,ind_test,
                                            alpha=alpha, L1_wt=l1)

            end = time.time()
            if count <1:
                print("Time for tunning and training for 1 data point is {}".format(end-start))
            count+=1
            GLM_res_list.append(trainres)
            GLM_test_res_list.append(testres)
            
        e = time.time()
        print("Time for tunning and training for all data points is {}".format(e-s))
        res = glm.glm_loo_plot(fig_path = outpath,model_test_res_list = GLM_test_res_list,model_name = f"GLM_{lgtransmethod}_{protien_isotype}_fs_{len(current_x_cols)}",y_col_name = y_col_name,
                                no_data_pts =df.shape[0],model_train_res_list = GLM_res_list,
                                heatmap_figsize=heatmap_figsize, bar_figsize=bar_figsize,heatmap_annotate_text=heatmap_annotate_text, plot_auc =False) 
        
        feature_results[num_feat] = { "res":res,
                                      "Auc": res['roc_auc_info']['auc'],
                                      "FPR": res['roc_auc_info']['rates']['false positive rate'],
                                      "TPR": res['roc_auc_info']['rates']['true positive rate'],
                                      "alpha": alpha_wt,
                                      "l1": l1_wt}
    
    best_feat = max(feature_results,key=lambda x: feature_results[x]["Auc"])

    best_result = feature_results[best_feat]
    
    feature_results_df = pd.DataFrame.from_dict({feat_num: {"Auc": vals["Auc"],"FPR": vals["FPR"],"TPR": vals["TPR"]}
                                                 for feat_num, vals in feature_results.items()},orient="index")
    feature_results_df.index.name = "FeatureNumber"
    
    if cross_valid:
        l1l2df = pd.DataFrame({"Alpha": best_result["alpha"],"L1": best_result["l1"]})
        FileTools.write2Excel(outpath + "/L1_L2_weights_{}_{}.xlsx".format(lgtransmethod,protien_isotype),l1l2df)
        
    feature_results_df.to_csv(outpath + "/GLM_{}_{}_feature_selection_results.csv".format(lgtransmethod,protien_isotype),index=True)
    return best_result["res"]


def tune_grid_elastic_net(fig_path_liel, model_df, y_col_name, x_cols_list, cv_folds, model_name, test_size=0.25,
                          logistic=True,
                          alphas=[0.0005, 0.001, 0.005, 0.01, 0.05, 0.1, 0.2, 0.4, 0.7, 1, 5],
                          l1s=[0.0005, 0.001, 0.005, 0.01, 0.05, 0.1, 0.2, 0.4, 0.7, 1, 5], plotalphal1=False):
    """
    Drop-in replacement for the original nested-loop version. GridSearchCV fits every
    (alpha, l1) x cv-fold combination in parallel (n_jobs=-1) instead of the manual
    python loops over alphas/l1s + manual k-fold loop, so wall-clock time is roughly
    divided by the number of cores instead of scaling with len(alphas) * len(l1s) * cv_folds.
 
    Same signature and same return shape as the original: a DataFrame indexed by alpha
    (rows) and l1 (columns), so existing callers (e.g. elasticnetTune.idxmax(axis=1))
    keep working unchanged.
    """
    random.seed(1)
    np.random.seed(1)
 
    X = model_df[x_cols_list]
    y = model_df[y_col_name]
 
    if logistic:
        if cv_folds == len(model_df):
            cv = LeaveOneOut()
        else:
            cv = StratifiedKFold(n_splits=cv_folds, shuffle=True,random_state=42)
 
        estimator = SGDClassifier(loss="log_loss", penalty="elasticnet", max_iter=1000,
                                  n_jobs=-1)
        param_grid = {"alpha": alphas, "l1_ratio": l1s}
        scoring = "roc_auc"
    else:
        cv = sk_KFold(n_splits=cv_folds, shuffle=True)
        estimator = ElasticNet(max_iter=5000)
        # ElasticNet's alpha / l1_ratio map directly onto statsmodels' alpha / L1_wt
        param_grid = {"alpha": alphas, "l1_ratio": l1s}
        scoring = "neg_root_mean_squared_error"
 
    
    grid = GridSearchCV(estimator, param_grid, scoring=scoring, cv=cv, n_jobs=-1, refit=False)
    grid.fit(X, y)
 
    results = pd.DataFrame(grid.cv_results_)
    elastic = pd.DataFrame(index=alphas, columns=l1s, dtype=float)
 
    for _, row in results.iterrows():
        alpha_val = row["param_alpha"]
        l1_val = row["param_l1_ratio"]
 
        if logistic:
            score = row["mean_test_score"]          # AUC: higher is better
        else:
            score = -row["mean_test_score"]         # GridSearchCV negates RMSE internally
 
        elastic.loc[alpha_val, l1_val] = score
 
 
    return elastic