##### 25.3 Version Control for Bioinformatics Projects using Git V12
## Code review of <insert script> <insert version> ##
### <Date>
#### <Reviewer>

### Code review checklist
<table>
    <th>Property</th>
    <th>Description</th>
    <th>Notes</th>
    <th>Response</th>
    <tr>
        <td>Verification</td>
        <td>Does the code work as intended producing expected outputs from known inputs?</td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Imports</td>
        <td>Does the file have any “from package import *”? <br> 
            Are there any unused imports? <br>
            Do any imported packages have appropriate aliases</td>
        <td> - Comments - </td>
        <td></td>
    <tr>
        <td>Structure</td>
        <td>Is any code used more than twice that could be made into a separate function? <br>
            Is a function doing more than one task? <br>
            Incomplete code marked commented with TODOs?
        </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Variables</td>
        <td>Are variable names descriptive and appropriate <br>
            Same variable names not used more than once in same function <br>
            No hard coded values in production code <br>
            Check that any copying of objects is correct i.e. not assignment of new variable to existing object or soft copying instead of deep copying <br>
            No “x == True” should be “if x:” or “if x is True:”
        </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Intermediary (temporary) files</td>
        <td>Are intermediary files used to store data that could be stored in a programmatic object? <br>
            If intermediary files must be used, is there a risk of the file being overwritten or inappropriately appended to if the process stalls and is restarted? (consider using NamedTemporaryFile() instead) <br>
        </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Documentation</td>
        <td>Does file have a module level docstring? <br>
            Does each class/function have a docstring? <br>
            Are comments appropriate and descriptive of why rather than how?
        </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Classes</td>
        <td>Use @property instead of getters and setters</td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Style</td>
        <td> Is the code adhering to PEP8 and PEP257 coding standards? </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Testing</td>
        <td>Are there any unit tests? <br>
            What is test coverage?
        </td>
        <td> - Comments - </td>
        <td></td>
    </tr>
    <tr>
        <td>Database/API connections</td>
        <td>Does the repository contain database/login credentials that need to be removed? <br>
            Are any passwords/usernames included that should be stored elsewhere?        
        </td>
        <td> - Comments - </td>
        <td></td>