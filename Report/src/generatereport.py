import ast
import os
import json
import pandas as pd

class GenerateReport(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters

    def initialize(self):
        self.TestsOrdered = self.runParameters['report']['metadata']['tests_ordered']

        tests_mapping = {
            'CHPCO': 'CHPCO_multi' if self.runParameters['report']['results'].get('donor2') else 'CHPCO_single',
            'LSC33': 'LSC33_multi' if self.runParameters['report']['results'].get('donor2') else 'LSC33_single',
            'LSC03': 'LSC03_multi' if self.runParameters['report']['results'].get('donor2') else 'LSC03_single'
                }
    
        if self.TestsOrdered in tests_mapping:
            self.TestsOrdered = tests_mapping[self.TestsOrdered]

        self.Report = []
        self.Template = self.runParameters['local_db']['report_templates']
        self.Template = self.Template[self.Template['tests_ordered'] == self.TestsOrdered]
        self.fields_mapping = json.loads(self.Template['fields_mapping'].values[0])
        self.result_header = self.Template['result'].values[0]
        self.header = self.Template['header'].values[0]

    def get_blank(self, step):
        if step.lower() != 'blank':
            return
        if self.Report and self.Report[-1] == '':
            return
        self.Report.append('')

    def get_field_value(self, field):
        if field == "interpretation":
            interpretation_template = self.Template['interpretation'].values[0]
            markers = self.runParameters['report']['results']['informative']
            sd = self.runParameters['report']['results']['sd']
            sptype = self.runParameters['report']['metadata'].get('specimen_type', '')
            donor1_firstname = self.runParameters['report']['metadata'].get('donor1_firstname', '')
            donor1_lastname = self.runParameters['report']['metadata'].get('donor1_lastname', '')
            interpretation = interpretation_template.replace("[ ]", "{}".format(markers), 1)
            interpretation = interpretation.replace("[ ]", "{}".format(sptype), 1)
            interpretation = interpretation.replace("[ ]", "{}".format(sd), 1)
            if 'Donor1 ID' in interpretation_template and 'Donor2 ID' in interpretation_template:
                donor2_firstname = self.runParameters['report']['metadata'].get('donor2_firstname', '')
                donor2_lastname = self.runParameters['report']['metadata'].get('donor2_lastname', '')
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor1_firstname, donor1_lastname), 1)
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor2_firstname, donor2_lastname), 1)
            elif 'Donor ID':
                interpretation = interpretation.replace('[ ]', '{} {}'.format(donor1_firstname, donor1_lastname), 1)
            return interpretation
        elif field == "disclaimer":
            return self.Template['disclaimer'].values[0]
        elif field == "methodology":
            return self.Template['methodology'].values[0]
        elif field == "result":
            result_template = self.Template['result'].values[0]
            results = self.runParameters['report']['results']
            if 'Donor1 Mean' in result_template and 'Donor2 Mean' in result_template:
                result_filled = result_template.replace('[ ]', '{}'.format(results.get('donor1', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('donor2', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('recipient', '')), 1)
            elif 'Donor Mean' in result_template and 'Recipient Mean' in result_template:
                result_filled = result_template.replace('[ ]', '{}'.format(results.get('donor1', '')), 1)
                result_filled = result_filled.replace('[ ]', '{}'.format(results.get('recipient', '')), 1)
            else:
                result_filled = result_template
            return result_filled
        elif field == "patient_name":
            first_name = self.runParameters['report']['metadata'].get('first_name', '')
            middle_name = self.runParameters['report']['metadata'].get('middle_initial', '')
            last_name = self.runParameters['report']['metadata'].get('last_name', '')
            return "{}, {} {}".format(last_name, first_name, middle_name).strip()
        else:
            return self.runParameters['report']['metadata'].get(field, '')

    def run(self):
        self.initialize()
        self.Report.append(self.header)
        self.Report.append('')  # Add a blank line after the header

        ordered_fields = ast.literal_eval(self.Template['fields'].values[0])

        for field in ordered_fields:
            heading = self.fields_mapping.get(field, '')
            self.get_blank(heading)
            if heading:
                value = self.get_field_value(field)
                if value:
                    if field in ordered_fields[:4]:
                        self.Report.append("{} {}".format(heading, value))  # Field and value on the same line
                    else:
                        self.Report.append(heading)
                        self.Report.append(value)
                    self.Report.append('')  # Add a blank line after each field

        with open(self.runParameters['report_file'], 'w') as file:
            for line in self.Report:
                file.write(line + "\n")
