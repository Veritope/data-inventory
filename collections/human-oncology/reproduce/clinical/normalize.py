"""Load the selected public ClinicalTrials.gov v2 aggregate fields into SQLite.

Usage: python normalize.py CACHE_DIRECTORY NEW.sqlite
CACHE_DIRECTORY contains one subdirectory per NCT ID with the study file specified by the manifest.
Single-record responses use data.json. Batched API results use registry.json
with canonical JSON for the individual record. See acquire.py.
No network requests or credential handling. Use manifest.json to obtain the release.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3
import sys

ROOT=Path(__file__).resolve().parent
SCHEMA="""
CREATE TABLE trials(
    nct TEXT PRIMARY KEY, source_searches TEXT, scope TEXT, reviewed_id TEXT,
    brief_title TEXT, conditions TEXT, sponsor TEXT, status TEXT, phases TEXT, allocation TEXT,
    enrolled INTEGER, enrollment_type TEXT, start_date TEXT, completion_date TEXT,
    results_posted TEXT, updated TEXT, retrieved TEXT, source_url TEXT, sha256 TEXT,
    adverse_event_timeframe TEXT, other_event_threshold TEXT, why_stopped TEXT, study_type TEXT, intake TEXT, hash_scope TEXT, batch_sha256 TEXT);
CREATE TABLE outcomes(
    nct TEXT REFERENCES trials, outcome_index INTEGER, outcome_type TEXT,
    title TEXT, reporting_status TEXT, anticipated_date TEXT, timeframe TEXT,
    parameter TEXT, dispersion TEXT, unit TEXT, population TEXT, units_analyzed TEXT,
    PRIMARY KEY(nct,outcome_index)) WITHOUT ROWID;
CREATE TABLE outcome_groups(
    nct TEXT, outcome_index INTEGER, group_id TEXT, group_title TEXT,
    PRIMARY KEY(nct,outcome_index,group_id),
    FOREIGN KEY(nct,outcome_index) REFERENCES outcomes) WITHOUT ROWID;
CREATE TABLE outcome_denominators(
    nct TEXT, outcome_index INTEGER, class_index INTEGER, denom_index INTEGER,
    group_id TEXT, units TEXT, value TEXT,
    FOREIGN KEY(nct,outcome_index,group_id) REFERENCES outcome_groups);
CREATE TABLE outcome_values(
    nct TEXT, outcome_index INTEGER, class_index INTEGER, class_title TEXT, category_index INTEGER,
    category_title TEXT, measurement_index INTEGER, group_id TEXT, value TEXT, spread TEXT,
    lower_limit TEXT, upper_limit TEXT, comment TEXT,
    PRIMARY KEY(nct,outcome_index,class_index,category_index,measurement_index),
    FOREIGN KEY(nct,outcome_index,group_id) REFERENCES outcome_groups) WITHOUT ROWID;
CREATE TABLE outcome_comparisons(
    nct TEXT, outcome_index INTEGER, analysis_index INTEGER, group_ids_json TEXT,
    method TEXT, parameter TEXT, estimate TEXT, p_value TEXT, ci_level TEXT, ci_sides TEXT,
    ci_low TEXT, ci_high TEXT, test_type TEXT, group_description TEXT, p_value_comment TEXT,
    PRIMARY KEY(nct,outcome_index,analysis_index),
    FOREIGN KEY(nct,outcome_index) REFERENCES outcomes) WITHOUT ROWID;
CREATE TABLE event_groups(
    nct TEXT REFERENCES trials, group_id TEXT, group_title TEXT,
    deaths INTEGER, deaths_at_risk INTEGER, serious_affected INTEGER, serious_at_risk INTEGER,
    other_affected INTEGER, other_at_risk INTEGER,
    PRIMARY KEY(nct,group_id)) WITHOUT ROWID;
CREATE TABLE event_terms(
    nct TEXT REFERENCES trials, event_type TEXT, term_index INTEGER, term TEXT, organ_system TEXT,
    vocabulary TEXT, assessment TEXT,
    PRIMARY KEY(nct,event_type,term_index)) WITHOUT ROWID;
CREATE TABLE event_counts(
    nct TEXT, event_type TEXT, term_index INTEGER, group_id TEXT,
    at_risk INTEGER, affected INTEGER, event_count INTEGER,
    FOREIGN KEY(nct,event_type,term_index) REFERENCES event_terms,
    FOREIGN KEY(nct,group_id) REFERENCES event_groups);
CREATE TABLE flow_groups(
    nct TEXT REFERENCES trials, group_id TEXT, group_title TEXT, PRIMARY KEY(nct,group_id)) WITHOUT ROWID;
CREATE TABLE participant_flow(
    nct TEXT, period_index INTEGER, period TEXT, kind TEXT, row_index INTEGER, detail TEXT,
    group_id TEXT, people TEXT, units TEXT, FOREIGN KEY(nct,group_id) REFERENCES flow_groups);
CREATE INDEX by_event ON event_counts(nct,event_type,term_index,group_id);
CREATE INDEX by_term ON event_terms(term);
CREATE INDEX by_outcome ON outcomes(outcome_type,reporting_status);
CREATE INDEX by_denom ON outcome_denominators(nct,outcome_index,group_id,class_index);
CREATE INDEX by_flow ON participant_flow(nct,group_id);
CREATE VIEW outcome_reporting AS
    SELECT o.*,coalesce(meas.values_reported,0) AS values_reported,
           coalesce(meas.groups_with_values,0) AS groups_with_values,
           coalesce(meas.blank_or_na,0) AS blank_or_na
    FROM outcomes o LEFT JOIN (
      SELECT nct,outcome_index,count(*) values_reported,count(DISTINCT group_id) groups_with_values,
          sum(value IS NULL OR upper(trim(value)) IN ('','NA','N/A','NOT AVAILABLE','NOT ESTIMABLE')) blank_or_na
      FROM outcome_values GROUP BY nct,outcome_index
    ) meas USING(nct,outcome_index);
CREATE VIEW clinical_denominators AS
    SELECT d.nct,d.outcome_index,d.group_id,d.class_index,d.denom_index,d.units,d.value,
           CASE WHEN d.class_index=0 THEN 'outcome' ELSE 'class' END AS scope,
           g.group_title,o.title,o.reporting_status,o.timeframe,t.enrolled,t.enrollment_type
    FROM outcome_denominators d JOIN outcome_groups g USING(nct,outcome_index,group_id)
    JOIN outcomes o USING(nct,outcome_index) JOIN trials t USING(nct);
CREATE VIEW primary_results AS
    SELECT t.nct,t.scope,t.reviewed_id,t.study_type,t.intake,t.status,t.enrolled,t.enrollment_type,t.why_stopped,o.outcome_index,o.title,o.reporting_status,
        o.parameter,o.unit,o.dispersion,o.timeframe,g.group_id,g.group_title,
        v.class_index,v.class_title,v.category_index,v.category_title,
        v.value,v.spread,v.lower_limit,v.upper_limit,v.comment
    FROM trials t JOIN outcomes o USING(nct)
    LEFT JOIN outcome_groups g USING(nct,outcome_index)
    LEFT JOIN outcome_values v USING(nct,outcome_index,group_id)
    WHERE o.outcome_type='PRIMARY';
CREATE VIEW trial_reporting AS
    SELECT t.nct,t.scope,t.reviewed_id,t.study_type,t.intake,t.status,t.enrolled,t.enrollment_type,t.why_stopped,t.brief_title,count(o.outcome_index) AS outcomes,
        SUM(CASE WHEN o.reporting_status='POSTED' THEN 1 ELSE 0 END) AS posted,
        SUM(CASE WHEN o.reporting_status='NOT_POSTED' THEN 1 ELSE 0 END) AS not_posted,
        SUM(o.reporting_status IS NULL AND o.outcome_index IS NOT NULL) AS unmarked
    FROM trials t LEFT JOIN outcomes o USING(nct) GROUP BY t.nct;
"""

def add_trials(db,source,manifest):
    db.execute("PRAGMA foreign_keys=ON")
    assert db.execute("PRAGMA foreign_keys").fetchone()[0]==1
    db.executescript(SCHEMA)
    stats=Counter()
    def put(table,*values):
        db.execute("INSERT INTO "+table+" VALUES("+",".join(["?"]*len(values))+")",values)
        stats[table]+=1
    for ref in manifest['studies']:
        nct=ref['nct']
        assert nct.startswith('NCT') and len(nct)==11 and nct[3:].isdigit()
        name=ref.get('cache_name','data.json')
        assert name in ('data.json','registry.json')
        payload=(source/nct/name).read_bytes()
        if hashlib.sha256(payload).hexdigest()!=ref['sha256']:
            raise ValueError(nct+' has a different hash. Seek the original snapshot or review the new release.')
        j=json.loads(payload)
        p=j['protocolSection']
        assert p['identificationModule']['nctId']==nct and j['hasResults']
        d=p.get('designModule',{})
        e=d.get('enrollmentInfo',{})
        s=p['statusModule']
        def date(name):
            return s.get(name+'Struct',{}).get('date')
        r=j['resultsSection']
        a=r.get('adverseEventsModule',{})
        put('trials',nct,','.join(ref['searches']),ref['scope'],ref.get('reviewed_id'),
            p['identificationModule']['briefTitle'],' | '.join(p['conditionsModule']['conditions']),
            p['sponsorCollaboratorsModule']['leadSponsor']['name'],s['overallStatus'],
            ','.join(d.get('phases',[])),d.get('designInfo',{}).get('allocation'),
            e.get('count'),e.get('type'),date('startDate'),date('completionDate'),
            date('resultsFirstPostDate'),date('lastUpdatePostDate'),ref['checked_at'],ref['url'],ref['sha256'],
            a.get('timeFrame'),a.get('frequencyThreshold'),ref.get('why_stopped'),d.get('studyType'),
            ref.get('intake','focused'),ref.get('hash_scope','http_response'),ref.get('batch_sha256'))
        for i,m in enumerate(r.get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]),1):
            put('outcomes',nct,i,m['type'],m['title'],m.get('reportingStatus'),m.get('anticipatedPostingDate'),
                m.get('timeFrame'),m.get('paramType'),m.get('dispersionType'),m.get('unitOfMeasure'),
                m.get('populationDescription'),m.get('typeUnitsAnalyzed'))
            groups=m.get('groups',[])
            for g in groups:
                put('outcome_groups',nct,i,g['id'],g['title'])
            def denominators(section,ci):
                for q,den in enumerate(section.get('denoms',[]),1):
                    for count in den['counts']:
                        put('outcome_denominators',nct,i,ci,q,count['groupId'],den['units'],count['value'])
            denominators(m,0)
            for ci,cls in enumerate(m.get('classes',[]),1):
                denominators(cls,ci)
                for xi,cat in enumerate(cls.get('categories',[]),1):
                    if cat.get('denoms'):
                        raise ValueError('New denominator scope')
                    for vi,val in enumerate(cat.get('measurements',[]),1):
                        put('outcome_values',nct,i,ci,cls.get('title'),xi,cat.get('title'),vi,val['groupId'],
                            val.get('value'),val.get('spread'),val.get('lowerLimit'),val.get('upperLimit'),val.get('comment'))
            for ai,ana in enumerate(m.get('analyses',[]),1):
                assert set(ana['groupIds'])<={g['id'] for g in groups}
                put('outcome_comparisons',nct,i,ai,json.dumps(ana['groupIds']),
                    *(ana.get(q) for q in ('statisticalMethod','paramType','paramValue','pValue','ciPctValue',
                        'ciNumSides','ciLowerLimit','ciUpperLimit','nonInferiorityType','groupDescription','pValueComment')))
        for g in a.get('eventGroups',[]):
            put('event_groups',nct,g['id'],g['title'],
                *(g.get(kind+'Num'+name)for kind in ['deaths','serious','other'] for name in ['Affected','AtRisk']))
        for kind in ['serious','other']:
            for ti,term in enumerate(a.get(kind+'Events',[]),1):
                put('event_terms',nct,kind,ti,term.get('term'),term.get('organSystem'),term.get('sourceVocabulary'),term.get('assessmentType'))
                for x in term['stats']:
                    put('event_counts',nct,kind,ti,x['groupId'],x.get('numAtRisk'),x.get('numAffected'),x.get('numEvents'))
        flow=r.get('participantFlowModule',{})
        for g in flow.get('groups',[]):
            put('flow_groups',nct,g['id'],g['title'])
        for pi,period in enumerate(flow.get('periods',[]),1):
            for kind,nested in [('milestones','achievements'),('dropWithdraws','reasons')]:
                for event_i,item in enumerate(period.get(kind,[]),1):
                    for x in item[nested]:
                        put('participant_flow',nct,pi,period.get('title'),kind,event_i,item.get('type'),
                            x['groupId'],x.get('numSubjects'),x.get('numUnits'))
    assert stats['trials']==len(manifest['studies'])
    assert not list(db.execute("PRAGMA foreign_key_check"))
    return dict(stats)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run Python with validation enabled.')
    dest=Path(sys.argv[2])
    if dest.exists():
        raise FileExistsError('Use a new filename')
    with sqlite3.connect(dest) as db:
        stats=add_trials(db,Path(sys.argv[1]),json.loads((ROOT/'manifest.json').read_text()))
        assert db.execute("PRAGMA integrity_check").fetchone()[0]=='ok'
        print(json.dumps(stats,indent=2))
